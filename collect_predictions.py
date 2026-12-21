"""Audit the three corrected model runs and recover their aligned predictions."""

import argparse
import gzip
import hashlib
import json
from pathlib import Path

import numpy as np
import pandas as pd

from finalize_reference import study_spec, require
from score_ledger import PRIMARY as primary, SECONDARY, CORRECTED, read

if not __debug__:
    raise RuntimeError("Run with Python assertions enabled; do not use -O.")


def records(path):
    with (gzip.open(path, 'rt') if path.suffix == '.gz' else path.open()) as source:
        return [json.loads(line) for line in source]


letters=dict(zip('ALA ARG ASN ASP CYS GLN GLU GLY HIS ILE LEU LYS MET PHE PRO SER THR TRP TYR VAL'.split(),'ARNDCQEGHILKMFPSTWYV'))
def coordinates(path):
    seq={}
    for line in path.read_text().splitlines():
        if line.startswith('ATOM  ') and line[12:16].strip()=='CA':
            ident=(line[21],int(line[22:26]),line[26])
            symbol=letters[line[17:20]]
            assert seq.setdefault(ident,symbol)==symbol
    return seq
def keyed(path):
    rows=records(path)
    mapping={row['model_variant_id']:row for row in rows}
    assert len(mapping)==len(rows)
    return mapping
def identities(dataset, home):
    all_checked = []
    inputs=home/'data/input'
    outputs=home/'data/output'
    ref=json.loads((inputs/'reference_contracts.json').read_text())[dataset]
    native=coordinates(inputs/ref['pdb_filename'])
    normalized=[coordinates(inputs/(mode+'.pdb')) for mode in ('fx','evo')]
    pack=keyed(outputs/'packppi/production/worker_0.jsonl')
    source=keyed(inputs/'current_source_records.jsonl.gz')
    mappings=keyed(inputs/'mutation_contracts.jsonl.gz')
    submitted=dict(json.loads((inputs/'jobs.json').read_text()))
    assert set(source)==set(pack)==set(mappings)==set(submitted)
    assert len(submitted)==len(set(submitted.values()))
    pairs={(row['model_variant_id'],row['protocol']):row for row in records(outputs/'structure_pairs.jsonl')}
    graph={(row['model_variant_id'],row['protocol']):row for row in records(outputs/'graphs.jsonl')}
    assert len(graph)==len(pairs)==2*len(submitted)
    for identifier,job in submitted.items():
        assert mappings[identifier]['dataset'] == source[identifier]['dataset'] == dataset
        assert mappings[identifier]['split'] == source[identifier]['split'] == 'parent'
        mutation,=mappings[identifier]['mutations']
        original=source[identifier]['mutation_positions_and_amino_acid_changes']
        assert original==f"{mutation['input_chain']}:{mutation['input_pos']}:{mutation['wt']}>{mutation['mt']}"
        chain=ref['ab_chain_map'][mutation['input_chain']]
        author_site=(chain,*mutation['pos'])
        assert chain==mutation['chain']
        ordinal=[site for site in native if site[0]==chain].index(author_site)+1
        assert native[author_site]==mutation['wt']!=mutation['mt']
        assert all(model[(chain,ordinal,' ')]==native[author_site] for model in normalized)
        assert job==f"{mutation['wt']}{chain}{ordinal}{mutation['mt']};"
        applied,=pack[identifier]['submitted_mutations']
        assert pack[identifier]['mutation_contract']==original
        assert (applied['chain'],applied['wt'],applied['mt'])==(chain,mutation['wt'],mutation['mt'])
        parsed_sites=sorted(native,key=lambda site:site[0])
        assert parsed_sites[applied['model_index']]==author_site,(identifier,author_site,parsed_sites[applied['model_index']])
        for builder in ('FoldX_built','EvoEF2_built'):
            record=pairs[identifier,builder]
            assert record['mutation_string']==job and record['ag_chains']==ref['ag_chains']
            assert all(graph[identifier,builder][key]==record[key] for key in ('wt_sha256','mut_sha256','mutation_string'))
        all_checked.append([dataset,identifier,original,chain,author_site[1],author_site[2].strip(),ordinal,job,mappings[identifier]['variant_id']])

    columns = ['dataset', 'model_variant_id', 'source_substitution', 'pdb_chain',
               'pdb_position', 'insertion', 'chain_ordinal', 'builder_input', 'variant_id']
    return pd.DataFrame(all_checked, columns=columns)


def assemble(dataset,home):
    inputs=home/'data/input'
    output=home/'data/output'
    labels=[item[0] for item in json.loads((inputs/'jobs.json').read_text())]
    count=len(labels)
    assert len(set(labels))==count
    ledger=pd.DataFrame(index=pd.Index(labels,name='model_variant_id'))
    assert count==CORRECTED[dataset]
    config=json.loads((inputs/'reference_contracts.json').read_text())[dataset]
    target=config['ag_chains']
    spec = study_spec(dataset)
    assert len(target) == len(set(target)) and set(target) == set(spec['expected'])
    assert set(config['ab_chain_map'].values()) == set(spec['antibody'])
    expected=config['pdb_sha256']
    assert Path(config['pdb_filename']).name == config['pdb_filename']
    assert hashlib.sha256((inputs/config['pdb_filename']).read_bytes()).hexdigest()==expected
    folded=records(inputs/'foldx_pairs.jsonl.gz')
    logs=records(inputs/'production_energies.jsonl.gz')
    table={entry['key']:entry for entry in logs}
    assert len(table)==len(logs)
    assert [entry['model_variant_id'] for entry in folded]==labels
    for item in folded:
        assert item['ag_chains']==target and len(target)==2
        for state in ('mut','wt'):
            energy=table[item[state+'_energy_key']]
            assert energy['status']=='complete' and energy['sha256']==item[state+'_sha256']
            assert set(energy['antigen'])==set(target)
            interface,stability=energy['commands']
            assert interface['returncode']==stability['returncode']==0
            assert '--command=AnalyseComplex' in interface['argv']
            assert '--command=Stability' in stability['argv']
            assert '--analyseComplexChains='+spec['antibody']+','+spec['expected'] in interface['argv']
            assert float(energy['stability_fields'][1])==energy['stability_energy']
            field=energy['interface_header'].index('Interaction Energy')
            assert float(energy['interface_fields'][field])==energy['interface_energy']
            assert {frozenset(group) for group in energy['interface_fields'][1:3]}=={frozenset(target),frozenset(config['ab_chain_map'].values())}
    dfx=read(output/'dfx/dfx.csv').set_index('model_variant_id',verify_integrity=True)
    assert set(dfx.index)==set(labels)
    dfx=dfx.loc[labels]
    build=json.loads((output/'build.json').read_text())
    ledger[primary[0]]=-dfx.build
    ledger[primary[1]]=-dfx.ddG_foldx
    assert np.allclose(dfx.build,[float(build[label]['total energy']) for label in labels],rtol=0,atol=1e-12)
    assert np.allclose(dfx.ddG_foldx,[table[item['mut_energy_key']]['interface_energy']-table[item['wt_energy_key']]['interface_energy'] for item in folded],rtol=0,atol=1e-12)
    assert np.allclose(dfx.stability_delta,[table[item['mut_energy_key']]['stability_energy']-table[item['wt_energy_key']]['stability_energy'] for item in folded],rtol=0,atol=1e-12)
    ledger['FoldX Stability on FoldX-built structures']=-dfx.stability_delta
    for column in dfx.columns:
        if column.startswith('dFX '):ledger[column.replace(' dFX_',' ').replace('_bind','')]=dfx[column]
    evo=pd.DataFrame.from_dict(json.loads((output/'evo.json').read_text()),orient='index')
    assert set(evo.index)==set(build)==set(labels)
    ledger[primary[2]]=evo.evo_whole
    ledger[primary[3]]=evo.evo_interface
    ledger['EvoEF2 BuildMutant + direct FoldX Stability']=evo.direct
    graph=pd.DataFrame(records(output/'graphs.jsonl'))
    assert len(graph)==count*2 and set(graph.status)=={'scored_native_single'}
    assert graph.binding_ranking_score.eq(graph.raw_prediction).all()
    for engine in ('FoldX','EvoEF2'):
        raw=graph[graph.protocol==engine+'_built'].set_index('model_variant_id',verify_integrity=True)
        ledger['Graphinity on '+engine+'-built structures']=raw.binding_ranking_score
    for name,location in [(primary[4],'usp/production/worker_*.jsonl'),(primary[5],'diff_resolved/production_*.jsonl'),(primary[6],'packppi/production/worker_*.jsonl')]:
        raw=pd.DataFrame([item for file in output.glob(location) for item in records(file)]).set_index('model_variant_id',verify_integrity=True)
        assert set(raw.index)==set(labels)
        raw=raw.loc[labels]
        assert len(raw)==count and set(raw.dataset)=={dataset} and set(raw.status)=={'scored'}
        if name==primary[6]:assert set(raw.reference_sha256)=={expected}
        if name==primary[4]:
            assert raw.mut_sha256.tolist()==[entry['mut_sha256'] for entry in folded]
            assert raw.wt_sha256.tolist()==[entry['wt_sha256'] for entry in folded]
        unscaled = raw.raw_ddg if name==primary[5] else raw.raw_prediction
        assert np.allclose(raw.strength_score, -unscaled, rtol=0, atol=1e-12)
        ledger[name]=raw.strength_score
    for approach in ('diff','stab'):
        assert json.loads((output/(approach+'_resolved/validation.json')).read_text())['passed']
    protocol=json.loads((output/'stab_resolved/validation.json').read_text())
    assert protocol['seeds']==list(range(5)) and protocol['draws_per_seed']==20
    stab=np.load(output/'stab_resolved'/(dataset+'_shard0.npz'))
    assert stab['seed_means'].shape==(5,count) and list(stab['seeds'])==list(range(5))
    pilot=np.load(output/'stab_resolved'/(dataset+'_pilot.npz'))
    frame=pd.DataFrame(stab['seed_means'].T,index=stab['identifiers'],columns=[f'seed_{seed}_20_draws' for seed in range(5)])
    error=abs(frame.loc[pilot['identifiers']].values-pilot['draws'].mean(axis=1).T).max()
    print(dataset,'StaB pilot max difference',error)
    assert error<=1e-3
    assert frame.index.is_unique and set(frame.index)==set(labels)
    assert np.isfinite(frame.to_numpy()).all()
    ledger[primary[7]]=frame.mean(axis=1)
    assert ledger.shape==(count,20)
    assert np.isfinite(ledger.to_numpy()).all()
    print(dataset,ledger.shape)
    assert set(ledger.columns)==set(primary+SECONDARY)
    return ledger


def collect(root, measurements):
    observed = read(measurements)
    corrected = []
    for dataset, count in CORRECTED.items():
        code = study_spec(dataset)['pdb']
        home = root if code == '4ZFF' else root / 'additional' / code
        scores = assemble(dataset, home)
        mapped = identities(dataset, home)
        reference = observed.loc[observed.dataset.eq(dataset)]
        require(len(reference) == len(mapped) == len(scores) == count and
                reference.split.eq('parent').all() and reference.mutation_count.eq(1).all(),
                'Unexpected correction population: ' + dataset)
        matched = mapped.merge(reference[['model_variant_id', 'experimental_strength']],
                               on='model_variant_id', validate='1:1')
        result = matched.merge(scores, on='model_variant_id', validate='1:1')
        require(len(result) == count, 'Unmatched predictions: ' + dataset)
        corrected.append(result)
    return pd.concat(corrected, ignore_index=True)


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('runs', type=Path)
    parser.add_argument('measurements', type=Path)
    parser.add_argument('output', type=Path)
    args = parser.parse_args()
    collect(args.runs, args.measurements).to_csv(args.output, index=False, mode='x')
