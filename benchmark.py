"""Compute rank agreement, matched-group ROC-AUC and the AbAgym distance comparison."""

import argparse
from pathlib import Path

import numpy as np
import pandas as pd

from finalize_reference import require
from score_ledger import KEY, PRIMARY, SECONDARY, read, unique
from sensitivity import analyze


def correlation(measurement, prediction):
    observed, predicted = np.asarray(measurement), np.asarray(prediction)
    require(observed.shape == predicted.shape and observed.ndim == 1 and len(observed) >= 2,
            'Expected two equally sized vectors')
    require(np.isfinite(observed).all() and np.isfinite(predicted).all(), 'Nonfinite rank input')
    ranks = pd.DataFrame({'observed': observed, 'predicted': predicted}).rank(method='average')
    centered = ranks.to_numpy() - ranks.mean().to_numpy()
    norm = np.sqrt((centered**2).sum(axis=0).prod())
    if not norm:
        return np.nan
    return float(centered[:, 0] @ centered[:, 1] / norm)


def area(quantitative, weak):
    """Probability of a higher score in the quantitative group, plus half credit for ties."""
    high = np.asarray(quantitative)
    low = np.sort(np.asarray(weak))
    require(high.ndim == low.ndim == 1 and len(high) and len(low), 'Both groups required')
    require(np.isfinite(high).all() and np.isfinite(low).all(), 'Nonfinite group score')
    lower = np.searchsorted(low, high, side='left')
    upper = np.searchsorted(low, high, side='right')
    return float((lower + upper).mean() / (2 * len(low)))


def family(name):
    return next((prefix for prefix in ('AbAgym', 'AbDesign') if name.startswith(prefix+'_')), 'AMAb')


def membership(quantitative, path):
    subset = quantitative.loc[quantitative.dataset.str.startswith('AbAgym_')].copy()
    keys = ['dataset', 'variant_id']
    selected = unique(subset, keys)
    published = pd.read_csv(path, dtype=str, keep_default_na=False)
    published['dataset'] = 'AbAgym_' + published.DMS_name
    matched = published.loc[published.dataset.isin(subset.dataset)].rename(columns={'mut_names':'variant_id'})
    proximal = unique(matched, keys)
    require(len(selected) == 5318 and selected.mutation_count.eq(1).all(), 'Expected 5,318 single substitutions')
    require(len(proximal) == 2416 and proximal.index.isin(selected.index).all(), 'Unexpected interface membership')
    require(np.allclose(selected.loc[proximal.index, 'experimental_strength'], -proximal.DMS_score.astype(float),
                        rtol=0, atol=1e-10), 'Interface file and measurements disagree')
    subset['stratum'] = np.where(selected.index.isin(proximal.index), 'proximal', 'distal')
    return subset


def calculate(data, methods):
    ranks, groups = [], []
    for dataset, block in data.groupby('dataset'):
        quantitative = block[block.split.eq('parent')]
        weak = block[block.split.eq('low_binding')]
        for method in methods:
            ranks.append([method, dataset, family(dataset), len(quantitative),
                          correlation(quantitative.experimental_strength, quantitative[method])])
            if len(weak):
                groups.append([method, dataset, len(quantitative), len(weak),
                               area(quantitative[method], weak[method])])
    return (pd.DataFrame(ranks, columns=['configuration','dataset','source','n','rho']),
            pd.DataFrame(groups, columns=['configuration','dataset','quantitative_n','weak_n','roc_auc']))


def verify_population(data):
    expected = read(Path(__file__).with_name('complexes.csv')).set_index('dataset', verify_integrity=True)
    counts = data.groupby(['dataset', 'split']).size().unstack(fill_value=0)
    require(set(counts.index) == set(expected.index) and set(counts.columns) == {'parent', 'low_binding'},
            'Expected the 28 study datasets and two sample types')
    require(counts.eq(expected[counts.columns]).all().all(), 'Unexpected count by dataset and group')
    controls = data.loc[data.mutation_count.eq(0)].set_index('dataset', verify_integrity=True)
    require(controls.split.to_dict() == expected.loc[expected.control_group.ne('none'), 'control_group'].to_dict(),
            'Identity controls assigned to the wrong groups')
    require(data.mutation_count.sum() == 586371 and data.mutation_count.mod(1).eq(0).all(),
            'Unexpected substitution counts')


def study(data, interface, output):
    unique(data, KEY)
    verify_population(data)
    require(data.split.value_counts().to_dict() == {'parent':21493, 'low_binding':59864},
            'Wrong benchmark population')
    require(data.variant_id.notna().all(), 'Missing source identifier')
    require(data.mutation_count.eq(0).sum() == 9 and (data.mutation_count >= 0).all(), 'Check controls')
    require(not data.duplicated(['dataset','model_variant_id']).any(), 'Nonunique model identifiers')
    methods = PRIMARY + SECONDARY if set(SECONDARY).intersection(data.columns) else PRIMARY
    require(np.isfinite(data[methods].to_numpy()).all(), 'Incomplete score table')
    quantitative = data[data.split.eq('parent')]
    distance = membership(quantitative, interface)
    ranks, groups = calculate(data, methods)
    require(groups.dataset.nunique() == 4, 'Expected four matched groups')
    undefined = ranks[ranks.rho.isna()]
    require(list(zip(undefined.dataset, undefined.configuration)) == [('4A8', PRIMARY[3])],
            'Unexpected undefined rank correlations')
    means = []
    for method in methods:
        values = ranks[ranks.configuration.eq(method)]
        for group in ('All', 'AbAgym', 'AbDesign', 'AMAb'):
            block = values if group == 'All' else values[values.source.eq(group)]
            means.append([method, 'Spearman', group, block.rho.count(), block.rho.mean(), block.rho.std()])
        auc = groups.loc[groups.configuration.eq(method), 'roc_auc']
        means.append([method, 'ROC-AUC', 'All', auc.count(), auc.mean(), auc.std()])
    subgroup = []
    for method in PRIMARY:
        for (dataset, stratum), block in distance.groupby(['dataset', 'stratum']):
            subgroup.append([method, dataset, stratum, len(block), correlation(block.experimental_strength, block[method])])
    require(len(subgroup) == 80, 'Missing AbAgym group')
    output.mkdir(exist_ok=False, parents=True)
    ranks.to_csv(output/'spearman_by_dataset.csv', index=False)
    groups.to_csv(output/'roc_auc_by_dataset.csv', index=False)
    pd.DataFrame(means, columns=['configuration','endpoint','group','defined','mean','sd']).to_csv(
        output/'macro_mean_sd.csv', index=False)
    ranks.pivot(index='dataset', columns='configuration', values='rho')[PRIMARY].to_csv(
        output/'Supplementary_Data_1.csv')
    pd.DataFrame(subgroup, columns=['configuration','dataset','stratum','n','rho']).to_csv(
        output/'Supplementary_Data_2.csv', index=False)
    analyze(output)


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('ledger', type=Path)
    parser.add_argument('interface', type=Path)
    parser.add_argument('output', type=Path)
    args = parser.parse_args()
    study(read(args.ledger), args.interface, args.output)
