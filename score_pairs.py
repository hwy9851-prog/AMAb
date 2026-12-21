"""Replay FoldX scoring on the existing matched structures for a corrected dataset."""

import argparse
import concurrent.futures
import gzip
import hashlib
import json
import math
import os
import shutil
import subprocess
import time
from pathlib import Path

from finalize_reference import require, study_spec
from score_ledger import CORRECTED

ENV = dict(os.environ, OMP_NUM_THREADS='1', OPENBLAS_NUM_THREADS='1', MKL_NUM_THREADS='1')


def input_key(row, state):
    token = '|'.join([row[state + '_sha256'], ''.join(row['ab_chains']), ''.join(row['ag_chains'])])
    return hashlib.sha256(token.encode()).hexdigest()

def execute(job, root, executable):
    folder = root / 'items' / job['key'][:2] / job['key']
    destination = folder / 'result.json'
    folder.mkdir(parents=True, exist_ok=False)
    source = Path(job['source'])
    if hashlib.sha256(source.read_bytes()).hexdigest() != job['sha256']:
        raise ValueError('Source PDB hash changed: ' + str(source))
    shutil.copyfile(source, folder / 'input.pdb')
    result = dict(job, commands=[], status='pending')
    for command in ['AnalyseComplex', 'Stability']:
        output = folder / command
        output.mkdir(exist_ok=True)
        args = [str(executable), '--command=' + command, '--pdb=input.pdb', '--pdb-dir=..', '--output-dir=.', '--water=-IGNORE']
        if command == 'AnalyseComplex':
            args.append('--analyseComplexChains=' + job['antibody'] + ',' + job['antigen'])
        started = time.perf_counter()
        process = subprocess.run(args, cwd=output, env=ENV, capture_output=True, text=True, timeout=240)
        (output / 'stdout.log').write_text(process.stdout)
        (output / 'stderr.log').write_text(process.stderr)
        result['commands'].append({'argv': args, 'returncode': process.returncode, 'worker_seconds': time.perf_counter() - started})
        if process.returncode:
            raise RuntimeError(str(output) + ': FoldX return code ' + str(process.returncode))
        if command == 'AnalyseComplex':
            files = list(output.glob('Interaction*.fxout'))
            if len(files) != 1:
                raise ValueError('Expected exactly one interaction table')
            lines = files[0].read_text().splitlines()
            header_index = next(index for index, line in enumerate(lines) if line.startswith('Pdb\t'))
            headers = lines[header_index].split('\t')
            data = [line.split('\t') for line in lines[header_index + 1:] if line.strip()]
            data = [fields for fields in data if len(fields) == len(headers)]
            if len(data) != 1:
                raise ValueError('Expected exactly one grouped interface row')
            fields = data[0]
            observed = {frozenset(fields[1]), frozenset(fields[2])}
            expected = {frozenset(job['antibody']), frozenset(job['antigen'])}
            if observed != expected:
                raise ValueError('Unexpected interface chain groups')
            result['interface_header'] = headers
            result['interface_fields'] = fields
            result['interface_energy'] = float(fields[headers.index('Interaction Energy')])
        else:
            files = list(output.glob('*_ST.fxout'))
            if len(files) != 1:
                raise ValueError('Expected one Stability output')
            fields = files[0].read_text().strip().split('\t')
            result['stability_fields'] = fields
            result['stability_energy'] = float(fields[1])
    if not all(math.isfinite(result[name]) for name in ('interface_energy', 'stability_energy')):
        raise ValueError('Nonfinite FoldX result')
    result['status'] = 'complete'
    temporary = destination.with_suffix('.tmp')
    temporary.write_text(json.dumps(result))
    temporary.replace(destination)
    return result


def plan(rows):
    pairs = [row.copy() for row in rows if row['protocol'] == 'FoldX_built']
    require(pairs, 'Missing paired FoldX structures')
    dataset = pairs[0]['dataset']
    spec = study_spec(dataset)
    require(dataset in CORRECTED and len(pairs) == CORRECTED[dataset], 'Wrong correction population')
    require(len({row['model_variant_id'] for row in pairs}) == len(pairs), 'Duplicate pairs')
    jobs = {}
    for row in pairs:
        antibody, antigen = ''.join(row['ab_chains']), ''.join(row['ag_chains'])
        require(row['dataset'] == dataset and row['split'] == 'parent', 'Wrong dataset or group')
        require(antibody == spec['antibody'] and antigen == spec['expected'], 'Wrong interface')
        for state in ['mut', 'wt']:
            key = input_key(row, state)
            row[state + '_energy_key'] = key
            jobs.setdefault(key, {'key': key, 'source': row[state + '_pdb'],
                                  'sha256': row[state + '_sha256'], 'antibody': antibody,
                                  'antigen': antigen, 'example_dataset': dataset})
        require(row['wt_energy_key'] != row['mut_energy_key'], 'Identical structures in a mutant pair')
    return pairs, jobs


def replay(manifest, executable, output, workers):
    require(executable.is_file() and workers > 0, 'Supply a trusted FoldX binary and a positive worker count')
    with manifest.open() as stream:
        pairs, jobs = plan(map(json.loads, stream))
    output.mkdir(parents=True, exist_ok=False)
    with concurrent.futures.ThreadPoolExecutor(max_workers=workers) as pool:
        tasks = [pool.submit(execute, job, output, executable.resolve()) for job in jobs.values()]
        results = [task.result() for task in tasks]
    for name, rows in [('foldx_pairs', pairs), ('production_energies', results)]:
        with gzip.open(output/(name+'.jsonl.gz'), 'wt') as stream:
            for row in rows:
                stream.write(json.dumps(row) + '\n')


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ('manifest', 'executable', 'output'):
        parser.add_argument(name, type=Path)
    parser.add_argument('--workers', type=int, default=1)
    replay(**vars(parser.parse_args()))
