"""Compare paired FoldX Stability and BuildModel terms using the recorded outputs."""

from pathlib import Path
import argparse
import gzip
import hashlib
import json
import numpy as np
import pandas as pd

from collect_predictions import records
from score_ledger import CORRECTED
from finalize_reference import study_spec


def compare(audit, release, deposits, runs, products):
    experiments = {}
    for dataset in CORRECTED:
        code = study_spec(dataset)['pdb']
        experiments[dataset] = runs if code == '4ZFF' else runs/'additional'/code
    products.mkdir(exist_ok=False, parents=True)
    sample=json.loads((audit/'sample.json').read_text())
    remote=json.loads((audit/'raw_server_extract.json').read_text())
    assert len(remote)==len(sample)==16
    headers=remote[0]['Dif_header'].split('\t')[1:]
    summary=[]
    components=['BackHbond','SideHbond','Energy_VdW','Electro','Energy_SolvP','Energy_SolvH','Energy_vdwclash','Entropy_sidec','Entropy_mainc',None,None,'cis_bond','energy_torsion','backbone_vdwclash','helix dipole','water bonds',None,'kn electrostatic',None,'Energy_Ionisation',None]
    mapping={name:label for name,label in zip(components,headers[1:]) if name}
    def parse(fields):
        return np.array(fields[1:1+len(headers)],dtype=float)
    for row,saved in zip(sample,remote):
        assert row['mut']==saved['mut'] and row['mut_hash']==saved['mut_hash'] and row['wt_hash']==saved['wt_hash']
        assert len(saved['Dif'])==1 and len(saved['Raw'])==2 and saved['Dif_header'].split('\t')[1:]==headers
        dif=parse(saved['Dif'][0].split('\t'))
        assert abs(dif[0]-row['build'])<1e-9
        raw={Path(line.split('\t')[0]).stem:parse(line.split('\t')) for line in saved['Raw']}
        wt=raw[Path(row['wt']).stem]
        mutant=raw[Path(row['mut']).stem]
        rescore=parse(row['mut_fields'])-parse(row['wt_fields'])
        assert abs(rescore[0]-row['stability'])<1e-9
        for term,build,original,after in zip(headers,dif,mutant-wt,rescore):
            summary.append(row['key']+[term,build,original,after,after-build])
    checks=pd.DataFrame(summary,columns=['dataset','split','model_variant_id','term','BuildModel_Dif','Raw_difference','Stability_difference','Stability_minus_BuildModel'])
    checks.to_csv(products/'term_check_16.csv',index=False)
    print('Raw vs Dif',(checks.Raw_difference-checks.BuildModel_Dif)[checks.term.eq('total energy')].abs().max())
    print(checks.assign(gap=checks.Stability_minus_BuildModel.abs()).groupby('term').gap.mean().nlargest(7))
    data=pd.read_csv(audit/'pair_index.csv.gz',float_precision='round_trip')
    data=data[data.mutation_count>0].copy()
    assert len(data)==81348
    inputs=[]
    hashes={}
    for kind in ('parent','low_binding'):
        path=deposits/(kind+'_predictions.tsv')
        hashes[path.name]=hashlib.sha256(path.read_bytes()).hexdigest()
        frame=pd.read_csv(path,sep='\t',float_precision='round_trip',usecols=['dataset','variant_id','ddG_foldx']+list(mapping))
        frame['split']=kind
        inputs.append(frame)
    keys=['dataset','split','model_variant_id']
    lookup=pd.concat(inputs).rename(columns={'variant_id':'model_variant_id',**mapping})
    donors=['score_donor_'+name for name in keys]
    lookup=lookup.rename(columns=dict(zip(keys,donors)))
    data=data.merge(lookup,on=donors,how='left',validate='many_to_one')
    print('not matched',data.ddG_foldx.isna().sum(), 'residual', (data.ddG_foldx+data['FoldX BuildModel total energy']).abs().max())
    assert np.isfinite(data.ddG_foldx).all() and np.allclose(data.ddG_foldx,-data['FoldX BuildModel total energy'],rtol=0,atol=1e-9)
    energy={}
    for line in gzip.open(release/'production_energies.jsonl.gz','rt'):
        row=json.loads(line)
        energy[row['key']]=parse(row['stability_fields'])
    differences={}
    for line in gzip.open(release/'foldx_pairs.jsonl.gz','rt'):
        row=json.loads(line)
        differences[tuple(row[key] for key in keys)]=energy[row['mut_energy_key']]-energy[row['wt_energy_key']]
    reloaded=pd.DataFrame([differences[index] for index in data[donors].itertuples(index=False,name=None)],columns=headers)
    assert np.allclose(reloaded['total energy'],-data['FoldX Stability on FoldX-built structures'],atol=1e-9,rtol=0)
    available=['total energy']+list(mapping.values())
    delta=reloaded[available]-data.rename(columns={'ddG_foldx':'total energy'})[available]
    actual=pd.concat([data[donors].rename(columns=dict(zip(donors,keys))),delta],axis=1).drop_duplicates().melt(id_vars=keys,var_name='term',value_name='difference')
    comparison=checks.merge(actual,on=keys+['term'],validate='one_to_one')
    print('Term alignment',len(comparison),(comparison.difference-comparison.Stability_minus_BuildModel).abs().max())
    assert len(comparison)==len(available)*len(remote) and (comparison.difference-comparison.Stability_minus_BuildModel).abs().max()<1e-8
    for dataset,home in experiments.items():
        mask=data.dataset.eq(dataset)
        labels=data.loc[mask,'model_variant_id']
        assert not checks.dataset.eq(dataset).any()
        build=json.loads((home/'data/output/build.json').read_text())
        energies={row['key']:parse(row['stability_fields']) for row in records(home/'data/input/production_energies.jsonl.gz')}
        vectors={row['model_variant_id']:energies[row['mut_energy_key']]-energies[row['wt_energy_key']] for row in records(home/'data/input/foldx_pairs.jsonl.gz')}
        assert set(labels)==set(vectors)==set(build)
        recalculated=pd.DataFrame.from_dict(vectors,orient='index',columns=headers)[available]-pd.DataFrame.from_dict(build,orient='index')[available].astype(float)
        assert np.isfinite(recalculated.to_numpy()).all()
        delta.loc[mask,available]=recalculated.loc[labels,available].values
    res=[]
    for label,subset in [('combined',delta),('weak',delta[data.split=='low_binding']),('quantitative',delta[data.split=='parent'])]:
        magnitudes=subset.abs()
        top=magnitudes.drop(columns='total energy').idxmax(axis=1).value_counts()
        for term in magnitudes:
            res.append([label,term,len(subset),magnitudes[term].mean(),magnitudes[term].median(),magnitudes[term].max(),top.get(term,0)])
    result=pd.DataFrame(res,columns=['subset','term','n','mean_absolute_difference','median_absolute_difference','maximum_absolute_difference','first_largest_count'])
    result.to_csv(products/'term_summary_full.csv',index=False)
    print(result[result.subset=='combined'].nlargest(8,'mean_absolute_difference').round(5).to_string(index=False))
    (products/'component_source_hashes.json').write_text(json.dumps(hashes,indent=2))


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ('audit', 'release', 'deposits', 'runs', 'products'):
        parser.add_argument(name, type=Path)
    compare(**vars(parser.parse_args()))
