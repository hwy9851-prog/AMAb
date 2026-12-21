"""Construct a one-to-one prediction table for the AMAb manuscript analysis."""

import argparse
from pathlib import Path

import numpy as np
import pandas as pd

from finalize_reference import require

KEY = ['dataset', 'split', 'model_variant_id']
PRIMARY = ['FoldX BuildModel total energy', 'FoldX AnalyseComplex',
           'EvoEF2 ComputeStability', 'EvoEF2 ComputeBinding',
           'USP-ddG', 'DiffAffinity', 'PackPPI', 'StaB-ddG']
SECONDARY = [f'dFX {terms} {model}' for terms in ('BuildModel', 'AnalyseComplex')
             for model in ('singles', 'doubles', 'triples', 'multiples')] + [
    'Graphinity on FoldX-built structures', 'Graphinity on EvoEF2-built structures',
    'EvoEF2 BuildMutant + direct FoldX Stability', 'FoldX Stability on FoldX-built structures']
CORRECTED = {'AbAgym_VEGF_2017b_G6': 988, 'AbDesign_1BJ1': 58, 'AbDesign_7KF0': 36}


def read(path):
    return pd.read_csv(path, float_precision='round_trip')


def unique(frame, keys):
    require(not frame[keys].isna().any().any(), f'Empty key in {keys}')
    return frame.set_index(keys, verify_integrity=True)


def aligned_scores(frame, scores, name):
    current = unique(scores, KEY)
    require(current.index.isin(frame.index).all(), f'Unexpected {name} records')
    current = current.reindex(frame.index)
    absent = ~frame.index.isin(scores.set_index(KEY).index)
    controls = frame.mutation_count.eq(0)
    if name in PRIMARY[4:]:
        allowed = controls
    elif name == SECONDARY[-2]:
        allowed = controls & (frame.index.get_level_values('split') == 'low_binding')
    else:
        allowed = np.zeros(len(frame), dtype=bool)
    require((~absent | allowed).all(), f'Missing non-control prediction: {name}')
    for field in ('mutation_count', 'experimental_strength'):
        require(np.allclose(frame.loc[~absent, field], current.loc[~absent, field],
                            equal_nan=True, rtol=0, atol=0), f'Measurement changed: {name}')
    result = current.strength_score.copy()
    result.loc[absent] = 0.0
    require(np.isfinite(result).all(), f'Nonfinite score: {name}')
    if name in PRIMARY[4:]:
        require(result[controls].eq(0).all(), 'Nonzero identity control')
    return result


def replace_corrected(frame, new, methods):
    keys = ['dataset', 'model_variant_id']
    replacements = unique(new, keys)
    subset = frame.dataset.isin(CORRECTED)
    old = unique(frame.loc[subset], keys)
    require(old.split.eq('parent').all(), 'Unexpected weak-binding record in VEGF correction')
    require(new.groupby('dataset').size().to_dict() == CORRECTED, 'Incomplete VEGF replacement')
    require(len(old) == len(replacements) and old.index.isin(replacements.index).all(),
            'Replacement keys differ from benchmark')
    matches = replacements.loc[old.index]
    for field in ('variant_id', 'experimental_strength'):
        require((old[field] == matches[field]).all(), f'Incorrect replacement {field}')
    require(np.isfinite(matches[methods].to_numpy()).all(), 'Invalid replacement')
    frame.loc[subset, methods] = matches[methods].to_numpy()
    return frame


def build(archive, replacement, methods):
    inputs = archive/'analysis'
    records = unique(read(inputs/'retained_measurements.csv.gz'), KEY)
    mapping = unique(read(archive/'population/all_record_crosswalk.csv'), KEY)
    require(records.index.isin(mapping.index).all(), 'Incomplete crosswalk')
    records['variant_id'] = mapping.variant_id.reindex(records.index)
    for method in methods:
        score_file = inputs/(method.replace(' ', '_') + '_paired_all.csv.gz')
        records[method] = aligned_scores(records, read(score_file), method)
    return replace_corrected(records.reset_index(), read(replacement), methods)


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('archive', type=Path)
    parser.add_argument('replacement', type=Path, help='Corrected variant_audit_and_scores.csv')
    parser.add_argument('output', type=Path)
    parser.add_argument('--primary-only', action='store_true')
    args = parser.parse_args()
    methods = PRIMARY if args.primary_only else PRIMARY + SECONDARY
    ledger = build(args.archive, args.replacement, methods)
    ledger.to_csv(args.output, index=False, mode='x')
    print(f'Wrote {len(ledger)} entries, {len(methods)} scores per entry')
