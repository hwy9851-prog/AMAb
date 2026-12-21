"""Paired whole-complex versus interface sensitivity analyses."""

import numpy as np
import pandas as pd
from score_ledger import PRIMARY as primary
if not __debug__:
    raise RuntimeError('Use Python without -O to retain all analysis checks.')


pairs = {"FoldX":primary[:2], "EvoEF2":primary[2:4]}

vegf='AbAgym_VEGF_2017b_G6'
groups=['proximal','distal']
def signed_rank(differences):
    paired=differences.dropna()
    nonzero=paired[paired!=0]
    ranks=nonzero.abs().rank(method='average').mul(2).astype(int)
    total=int(ranks.sum())
    observed=int(ranks[nonzero>0].sum())
    ways=np.zeros(total+1,dtype=np.int64)
    ways[0]=1
    for weight in ranks:
        ways[weight:]=ways[weight:]+ways[:-weight]
    assert int(ways.sum())==2**len(nonzero)
    tail=ways[:min(observed,total-observed)+1].sum()
    return dict(n_pairs=len(paired),wins=int((paired>0).sum()),median_delta=float(paired.median()),
                exact_p=min(1.0,2*float(tail)/2**len(nonzero)))
def analyze(files):
    products = files
    full=pd.read_csv(files/'Supplementary_Data_1.csv',float_precision='round_trip').set_index('dataset',verify_integrity=True)
    strat=pd.read_csv(files/'Supplementary_Data_2.csv',float_precision='round_trip')
    assert len(full)==28 and full.columns.tolist()==primary
    assert len(strat)==80 and strat.groupby(['dataset','stratum']).n.nunique().eq(1).all()
    assert strat.dataset.nunique()==5 and strat.dataset.str.startswith('AbAgym_').all()
    assert strat.groupby(['configuration','dataset','stratum']).size().eq(1).all()
    assert strat.loc[strat.dataset.eq(vegf)].groupby('stratum').n.first().sum()==988
    overall=[]
    results=[]
    differences=[]
    for cohort in ('primary','exclude_VEGF'):
        wide=full if cohort=='primary' else full.drop(vegf)
        data=strat if cohort=='primary' else strat.loc[strat.dataset.ne(vegf)]
        for program,(whole,interface) in pairs.items():
            overall.append(dict(cohort=cohort,program=program,n_datasets=len(wide),n_whole=int(wide[whole].count()),
                whole_mean=wide[whole].mean(),n_interface=int(wide[interface].count()),interface_mean=wide[interface].mean(),
                **signed_rank(wide[whole]-wide[interface])))
        for group in groups:
            frame=data[data.stratum==group]
            n_entries=int(frame.groupby('dataset').n.first().sum())
            pivot=frame.pivot(index='dataset',columns='configuration',values='rho')
            assert not pivot.isna().any().any()
            for method in primary:
                values=pivot[method]
                results.append(dict(cohort=cohort,stratum=group,configuration=method,n_datasets=len(values),
                    n_entries=n_entries,mean=values.mean(),std=values.std(ddof=1)))
            for program,(whole,interface) in pairs.items():
                paired=pivot[whole]-pivot[interface]
                differences.append(dict(cohort=cohort,stratum=group,program=program,n_datasets=len(pivot),n_entries=n_entries,
                    whole_mean=pivot[whole].mean(),interface_mean=pivot[interface].mean(),mean_delta=paired.mean(),
                    wins=int((paired>0).sum())))
    whole_data=pd.DataFrame(overall)
    grouped=pd.DataFrame(results)
    delta=pd.DataFrame(differences)
    assert whole_data.n_pairs.tolist()==[28,27,27,26]
    print(whole_data.round(5).to_string(index=False))
    print(delta.round(4).to_string(index=False))
    whole_data.to_csv(products/'Overall_sensitivity.csv',index=False)
    grouped.to_csv(products/'Table_S7_sensitivity.csv',index=False)
    delta.to_csv(products/'Distance_sensitivity.csv',index=False)
