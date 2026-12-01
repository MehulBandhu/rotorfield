"""Descriptive stability checks; do not replace the frozen primary test."""
import json
import numpy as np,pandas as pd
from design import R
D=pd.read_csv(R/'mission_metrics.csv');corners=np.load(R/'data/navigation_windows.npz')['test_corners'];blocks=np.floor((corners+63.5)*.2/32).astype(int);labels=[tuple(blocks[mid%32]) for mid in range(100)];unique=sorted(set(labels));k=np.array([unique.index(x) for x in labels]);rng=np.random.default_rng(2026113017);W=rng.multinomial(len(unique),np.ones(len(unique))/len(unique),size=5000);rows=[];lobo=[]
for cid in range(17):
 p=D[D['case'].eq(cid)].pivot(index='mission',columns='method',values='gap_rms_m');eligible=D[D['case'].eq(cid)&D.method.eq('full')].set_index('mission').gap_fraction*801>=10;g=eligible.values
 for method in [x for x in p.columns if x!='full']:
  v=np.log((p[method].values+1)/(p.full.values+1));s=np.bincount(k,weights=np.where(g,v,0),minlength=len(unique));c=np.bincount(k,weights=g.astype(float),minlength=len(unique));den=W@c;boot=np.divide(W@s,den,out=np.full(len(W),np.nan),where=den>0);rows.append(dict(case=cid,method=method,n=int(g.sum()),geometric_gap_error_ratio_vs_full=np.exp(np.mean(v[g])),pointwise_ratio_lower=np.exp(np.nanquantile(boot,.05)),pointwise_ratio_upper=np.exp(np.nanquantile(boot,.95)),median_paired_gap_difference_m=np.median((p[method]-p.full).values[g])))
 if cid<7:
  for method in ['small','wide','safe']:
   for base in ['empty','empty_skip']:
    v=np.log((p[method].values+1)/(p[base].values+1));values=[float(np.mean(v[g&(k!=j)])) for j in range(len(unique))];lobo.append(dict(case=cid,method=method,baseline=base,min_leave_block_out_log_ratio=min(values),max_leave_block_out_log_ratio=max(values),all_leave_block_out_harmful=bool(np.all(np.array(values)>0)),all_leave_block_out_beneficial=bool(np.all(np.array(values)<0))))
pd.DataFrame(rows).to_csv(R/'full_map_comparisons.csv',index=False);pd.DataFrame(lobo).to_csv(R/'leave_block_out.csv',index=False);print('Secondary full-map comparisons and leave-block-out checks complete')
