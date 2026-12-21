"""Validate a curated variable-domain reference against its deposited assembly."""

import argparse
import csv
import hashlib
import json
from collections import defaultdict
from pathlib import Path

import numpy as np

from pdb_utils import AA3_TO_1


def require(condition, message):
    if not condition:
        raise ValueError(message)


def structures(path):
    chains = defaultdict(list)
    assemblies = []
    for line in path.read_text().splitlines():
        if line.startswith('ENDMDL'):
            break
        if line.startswith('REMARK 350 APPLY THE FOLLOWING TO CHAINS:'):
            assemblies.append(set(line.split(':', 1)[1].replace(',', ' ').split()))
        elif line.startswith('REMARK 350') and 'AND CHAINS:' in line and assemblies:
            assemblies[-1].update(line.split(':', 1)[1].replace(',', ' ').split())
        if not line.startswith('ATOM  '):
            continue
        require(len(line) >= 54 and line[21].strip(), 'Malformed ATOM record or blank chain')
        element = line[76:78].strip() or line[12:16].strip().lstrip('0123456789')[:1]
        if element not in ('H', 'D'):
            chains[line[21]].append(line)
    require(chains, f'No protein atoms: {path.name}')
    return dict(chains), assemblies


def coordinates(lines):
    points = np.array([[float(line[index:index+8]) for index in (30, 38, 46)] for line in lines])
    require(len(points) and np.isfinite(points).all(), 'Empty or nonfinite coordinate set')
    return points


def contacts(antibody, target):
    count = 0
    for offset in range(0, len(target), 120):
        block = target[offset:offset+120]
        nearby = antibody[((antibody >= block.min(axis=0) - 5) &
                           (antibody <= block.max(axis=0) + 5)).all(axis=1)]
        if len(nearby):
            squared = np.sum((block[:, None, :] - nearby[None, :, :])**2, axis=-1)
            count += int((squared.min(axis=1) <= 25).sum())
    return count


def residues(lines):
    sites = {}
    for line in lines:
        if line[12:16].strip() != 'CA':
            continue
        key = line[21], int(line[22:26]), line[26]
        amino = AA3_TO_1.get(line[17:20])
        require(amino and sites.setdefault(key, amino) == amino, f'Unknown or conflicting residue: {key}')
    require(sites, 'No alpha carbons')
    return sites


def from_deposit(raw, spec):
    require(spec['mode'] in ('occupancy', 'deposit'), 'Provide a reviewed parental structure with --curated')
    chains = {}
    for number, chain in enumerate(spec['antibody'], 1):
        start, end = int(spec[f'start{number}']), int(spec[f'end{number}'])
        keys = list(residues(raw[chain]))[start:end]
        retained = {(position, insertion) for _, position, insertion in keys}
        chains[chain] = [line for line in raw[chain] if (int(line[22:26]), line[26]) in retained]
    for chain in spec['expected']:
        lines = raw[chain]
        if spec['mode'] == 'occupancy':
            chosen = {}
            for line in lines:
                key = (line[22:27], line[12:16])
                if key not in chosen or float(line[54:60]) > float(chosen[key][54:60]):
                    chosen[key] = line
            lines = list(chosen.values())
        chains[chain] = lines
    return chains


def atom_digest(chains):
    text = '\n'.join(line[11:].rstrip() for chain in sorted(chains) for line in chains[chain])
    return hashlib.sha256(text.encode()).hexdigest()


def select_reference(source, curated, spec):
    raw, assemblies = structures(source)
    kept = structures(curated)[0] if curated else from_deposit(raw, spec)
    antibodies = spec['antibody']
    targets = spec['targets']
    selected = set(spec['assembly'])
    require(len(antibodies) == len(set(antibodies)) == 2, 'Expected a heavy and light chain')
    require(selected in assemblies and set(antibodies) <= selected, 'Check the deposited assembly')
    require(not set(antibodies).intersection(targets), 'Chain assigned to both partners')
    require(set(antibodies + targets) <= raw.keys(), 'Missing deposited target or antibody chain')
    require(set(antibodies) <= kept.keys() <= set(antibodies + targets), 'Unexpected curated chain set')
    for chain in antibodies:
        original = residues(raw[chain])
        current = residues(kept[chain])
        require(current.keys() <= original.keys(), f'{chain}: residue numbers differ from deposit')
        previous = defaultdict(list)
        for line in raw[chain]:
            if line[12:16].strip() == 'CA':
                previous[line[22:27]].append(line)
        for line in kept[chain]:
            if line[12:16].strip() == 'CA':
                residual = coordinates(previous[line[22:27]]) - coordinates([line])
                require(np.min(np.linalg.norm(residual, axis=1)) <= 0.1,
                        f'{chain}: verify reference identity and coordinate frame')
    antibody = coordinates([line for chain in antibodies for line in kept[chain]])
    counts = {chain: contacts(antibody, coordinates(raw[chain])) for chain in targets}
    active = {chain for chain in targets if chain in selected and counts[chain]}
    require(active == set(spec['expected']) and active, f'Unexpected contacts: {counts}')
    order = ''.join(dict.fromkeys(chain for chain in kept if chain in antibodies)) + spec['expected']
    result = {}
    for chain in order:
        lines = kept[chain] if chain in kept else raw[chain]
        if chain in active:
            require(contacts(antibody, coordinates(lines)) > 0, f'{chain}: retained copy has no contact')
            require(residues(lines) == residues(raw[chain]), f'{chain}: check antigen sequence and numbering')
            require(all(line[16] in (' ', 'A') for line in lines) or chain in kept,
                    f'{chain}: review alternate conformers before restoring')
        result[chain] = lines
    require(atom_digest(result) == spec['atom_sha256'],
            'Atom records differ from the reviewed input. Check deposit version, conformers and parent.')
    report = dict(dataset=spec['dataset'], pdb=spec['pdb'], antibody=list(antibodies),
                  antigen=list(spec['expected']), contacts=counts,
                  restored=sorted(active-kept.keys()), removed=sorted(kept.keys()-result.keys()),
                  source_sha256=hashlib.sha256(source.read_bytes()).hexdigest(),
                  curated_sha256=hashlib.sha256(curated.read_bytes()).hexdigest() if curated else None)
    return result, report


def save_reference(source, curated, spec, output):
    cleaned, audit = select_reference(source, curated, spec)
    atoms = [line for lines in cleaned.values() for line in lines]
    require(len(atoms) <= 99999, 'Too many atoms for PDB format')
    numbered = [line[:6] + f'{index:5}' + line[11:] for index, line in enumerate(atoms, 1)]
    sequences = {chain: ''.join(residues(lines).values()) for chain, lines in cleaned.items()}
    output.mkdir(parents=True, exist_ok=False)
    destination = output / 'reference.pdb'
    destination.write_text('HEADER  CLEANED STRUCTURE - ' + spec['pdb'] + '\nREMARK   1 CHAINS: ' +
                           ','.join(cleaned) + '\n' + '\n'.join(numbered) + '\nEND\n')
    audit['reference_sha256'] = hashlib.sha256(destination.read_bytes()).hexdigest()
    (output/'reference.fasta').write_text(''.join(f'>{chain}\n{seq}\n' for chain, seq in sequences.items()))
    (output/'audit.json').write_text(json.dumps(audit, indent=2) + '\n')
    return audit


def study_spec(dataset):
    with Path(__file__).with_name('complexes.csv').open() as source:
        matches = [row for row in csv.DictReader(source) if row['dataset'] == dataset]
    require(len(matches) == 1, 'Unknown or ambiguous dataset identifier')
    return matches[0]


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('dataset')
    parser.add_argument('source', type=Path, help='Original PDB with REMARK 350 assembly chains')
    parser.add_argument('--curated', type=Path, help='Reviewed parental structure in author coordinates')
    parser.add_argument('output', type=Path, help='New directory')
    args = parser.parse_args()
    print(json.dumps(save_reference(args.source, args.curated, study_spec(args.dataset), args.output)))
