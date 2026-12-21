"""Reconstruct every retained substitution and compare it with the saved model instructions."""

import argparse
import csv
import gzip
import hashlib
import json
import re
from collections import Counter
from pathlib import Path

from collect_predictions import coordinates
from score_ledger import read, KEY


def verify(root, pairs, audit):
    original={entry['path']:entry['sha256'] for entry in json.loads((audit/'release_input_hashes.json').read_text())}
    references=json.loads((root/'data/input/reference_contracts.json').read_text())
    validated={}
    lookup={}
    def check_hash(path):
        value=hashlib.sha256(path.read_bytes()).hexdigest()
        assert original[str(path)]==value,path
        validated[str(path)]=value
    observed_sites={}
    for name,info in references.items():
        path=Path(info['local_path'])
        assert str(path) in original
        mapping,=path.parent.glob('*filled_pdb_v_region_metadata.csv')
        check_hash(path)
        check_hash(mapping)
        assert validated[str(path)]==info['pdb_sha256']
        observed_sites[name]=coordinates(path)
        lookup[name]={(entry['chain'],int(entry['filled_v_region_position'])):entry for entry in csv.DictReader(mapping.open())}
    print('Frozen reference / map checks',len(validated),flush=True)
    def stream(path):
        with gzip.open(path,'rt') as handle:
            for line in handle:
                yield json.loads(line)
    def key(row):
        return tuple(row[name] for name in ('dataset','split','model_variant_id'))
    def fingerprint(sites):
        return hashlib.sha256(repr(sorted(sites)).encode()).hexdigest()
    submitted={}
    for record in stream(pairs):
        assert key(record) not in submitted
        if record['sites']:
            expected = sorted(f"{site['logical_chain']}:{site['filled_position']}:{site['old']}>{site['new']}" for site in record['sites'])
            assert sorted(part.strip() for part in record['mutation_string'].split(';')) == expected, key(record)
        submitted[key(record)]=fingerprint([(item['logical_chain'],int(item['filled_position']),item['chain'],int(item['author_number']),item['insertion'].strip(),item['old'],item['new']) for item in record['sites']])
    archived={}
    for row in stream(root/'data/input/mutation_contracts.jsonl.gz'):
        assert key(row) not in archived
        archived[key(row)]=fingerprint([(item['input_chain'],item['input_pos'],item['chain'],int(item['pos'][0]),item['pos'][1].strip(),item['wt'],item['mt']) for item in row['mutations']])
    ids=set()
    counts=Counter()
    unique={}
    changes=0
    insertions=0
    errors=Counter()
    for record in stream(root/'data/output/population/retained_records.jsonl.gz'):
        dataset=record['dataset']
        assert key(record) not in ids
        ids.add(key(record))
        counts[dataset]+=1
        sites=[]
        for tag,label in [('H','heavy'),('L','light')]:
            reference=record['filled_pdb_'+label+'_v_region_sequence']
            observed=record['pdb_mutated_'+label+'_v_region_sequence']
            assert len(reference)==len(observed)
            for position,(before,after) in enumerate(zip(reference,observed),1):
                if before==after:
                    continue
                meta=lookup[dataset][tag,position]
                assert meta['coordinate_status']=='observed' and meta['amino_acid']==before
                number,code=re.fullmatch(r'(-?\d+)([A-Za-z]?)',meta['pdb_author_residue_id']).groups()
                actual=(record['ab_chain_map'][tag],int(number),code or ' ')
                assert observed_sites[dataset][actual]==before, (dataset,actual)
                insertions+=bool(code)
                sites.append((tag,position,record['ab_chain_map'][tag],int(number),code,before,after))
        assert len(sites)==int(record['pdb_mutation_count'])
        changes+=len(sites)
        donor=tuple(record['score_donor_'+name] for name in ('dataset','split','model_variant_id'))
        value=fingerprint(sites)
        if value!=submitted.get(donor):
            errors[(dataset,'saved structure mapping')]+=1
        if value!=archived.get(key(record)):
            errors[(dataset,'inference record')]+=1
        assert donor not in unique or unique[donor]==value
        unique[donor]=value
    print('Mapping discrepancies',errors,'events',changes,'with insertion codes',insertions)
    assert sum(counts.values())==81357 and changes==586371 and not errors
    assert len(counts)==28 and set(archived)==ids
    measurements=read(root/'data/output/analysis/retained_measurements.csv.gz')
    assert set(measurements[KEY].itertuples(index=False,name=None)) == ids
    print('Verified',len(ids),'retained records;',len(unique),'distinct score donors')


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ('root','pairs','audit'):
        parser.add_argument(name, type=Path)
    verify(**vars(parser.parse_args()))
