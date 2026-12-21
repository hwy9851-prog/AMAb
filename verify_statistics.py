"""Independently check study statistics using SciPy, not the benchmark implementations."""

import argparse
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import spearmanr, mannwhitneyu, wilcoxon

from score_ledger import read, PRIMARY, SECONDARY
from finalize_reference import require


def same(actual, expected):
    np.testing.assert_allclose(actual, expected, rtol=0, atol=1e-12, equal_nan=True)


def verify(ledger, interface, output):
    data = read(ledger)
    methods = PRIMARY + SECONDARY if SECONDARY[0] in data else PRIMARY
    parent = data[data.split == 'parent']
    weak = data[data.split == 'low_binding']
    published = pd.read_csv(interface, dtype=str, keep_default_na=False)
    members = set(zip('AbAgym_' + published.DMS_name, published.mut_names))
    ranks = read(output/'spearman_by_dataset.csv')
    areas = read(output/'roc_auc_by_dataset.csv')
    strata = read(output/'Supplementary_Data_2.csv')
    for table, layout, expected in [(ranks, ['configuration','dataset'], 28 * len(methods)),
                                     (areas, ['configuration','dataset'], 4 * len(methods)),
                                     (strata, ['configuration','dataset','stratum'], 80)]:
        require(len(table) == expected and not table.duplicated(layout).any(), 'Unexpected table keys')
    require(set(ranks.configuration) == set(areas.configuration) == set(methods), 'Unexpected methods')
    require(set(strata.configuration) == set(PRIMARY), 'Unexpected method in distance analysis')
    for row in ranks.itertuples():
        block = parent[parent.dataset == row.dataset]
        require(len(block) == row.n and len(block) > 1, 'Wrong dataset size')
        score = block[row.configuration]
        value = np.nan if score.nunique() == 1 else spearmanr(score, block.experimental_strength).statistic
        same(value, row.rho)
    for row in areas.itertuples():
        high = parent.loc[parent.dataset == row.dataset, row.configuration]
        low = weak.loc[weak.dataset == row.dataset, row.configuration]
        require((len(high), len(low)) == (row.quantitative_n, row.weak_n), 'Wrong matched groups')
        statistic = mannwhitneyu(high, low, method='asymptotic').statistic
        same(statistic / (len(high)*len(low)), row.roc_auc)
    for row in strata.itertuples():
        block = parent[parent.dataset == row.dataset]
        near = block.variant_id.map(lambda name: (row.dataset, name) in members)
        require(row.stratum in ('proximal', 'distal'), 'Unexpected group')
        chosen = block.loc[near if row.stratum == 'proximal' else ~near]
        require(len(chosen) == row.n and row.n > 1, 'Wrong distance-group size')
        same(spearmanr(chosen.experimental_strength, chosen[row.configuration]).statistic, row.rho)
    wide = ranks.pivot(index='dataset', columns='configuration', values='rho')
    overall = read(output/'Overall_sensitivity.csv')
    require(len(overall) == 4 and not overall.duplicated(['program','cohort']).any(), 'Wrong comparison count')
    for row in overall.itertuples():
        table = wide if row.cohort == 'primary' else wide.drop('AbAgym_VEGF_2017b_G6')
        total, interface_method = {'FoldX': PRIMARY[:2], 'EvoEF2': PRIMARY[2:4]}[row.program]
        delta = (table[total] - table[interface_method]).dropna()
        require(len(delta) == row.n_pairs and (delta > 0).sum() == row.wins, 'Wrong pair count')
        require(delta.abs().is_unique and not delta.eq(0).any(), 'Exact SciPy check requires no ties or zeros')
        same(wilcoxon(delta, method='exact').pvalue, row.exact_p)
    print('Checked', len(ranks), 'rank cells,', len(areas), 'areas,', len(strata),
          'distance cells and', len(overall), 'paired tests')


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    for argument in ('ledger', 'interface', 'output'):
        parser.add_argument(argument, type=Path)
    verify(**vars(parser.parse_args()))
