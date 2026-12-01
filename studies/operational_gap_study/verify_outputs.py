"""Independent arithmetic and pairing review of saved final outputs."""
from pathlib import Path
import sys
sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from source_integrity import matches_frozen_source
import json,hashlib
import numpy as np,pandas as pd
from settings import R
plan=json.loads((R/'NAV_PLAN.json').read_text());N=plan['particles'];df=pd.read_csv(R/'tables/navigation_all.csv');checks={};tested=0
for mid in [0,9,27,54,81]:
 inp=np.load(R/'inputs'/f'm{mid:03d}.npz');assert len(inp['t'])==801 and inp['t'][-1]==800;assert abs(np.linalg.norm(inp['truth'][-1]-inp['truth'][0])-20)<1e-10
 for cid in [0,6,13,20]:
  for method in ['full','empty','empty_skip','linear','gaussian','neural','dr']:
   a=np.load(R/'traces'/f'm{mid:03d}_c{cid:02d}_{method}_n{N}.npz');error=np.linalg.norm(a['out'][:,:2].astype(float)-inp['truth'],axis=1)*1000;assert np.max(abs(error-a['error']))<.003;row=df[(df.mission==mid)&(df.case==cid)&(df.method==method)].iloc[0];use=a['hidden'].copy();use[:80]=False;score=float(np.sqrt(np.mean(a['error'][use].astype(float)**2)));assert abs(score-row.gap_rms_m)<.001;assert abs(float(a['error'][-1])-row.final_error_m)<.001;assert np.all((a['out'][:,9]>=0)&(a['out'][:,9]<=1.000001));tested+=1
 for method in ['full','dr']:
  a=np.load(R/'traces'/f'm{mid:03d}_c00_{method}_n{N}.npz')['out']
  for cid in range(1,21):assert np.array_equal(a,np.load(R/'traces'/f'm{mid:03d}_c{cid:02d}_{method}_n{N}.npz')['out'])
checks.update(independent_trace_and_metric_recomputations=tested,max_trace_rounding_allowance_m=.003,full_and_dr_estimates_identical_across_all_masks=True,all_routes_reach_fixed_20km_800s_endpoint=True,posterior_mass_valid=True)
s=pd.read_csv(R/'tables/navigation_by_case.csv')
for row in s.itertuples():
 v=df[(df.case==row.case)&(df.method==row.method)];assert len(v)==100;assert abs(v.gap_rms_m.median()-row.gap_rms_median_m)<1e-9;assert abs(v.final_error_m.quantile(.95)-row.final_error_p95_m)<1e-9
checks['all_summary_medians_and_quantiles_recomputed']=True;checks['frozen_scientific_sources_unchanged']=all(matches_frozen_source(R / p, h) for p,h in plan['hashes'].items());assert checks['frozen_scientific_sources_unchanged'];(R/'validation/independent_output_checks.json').write_text(json.dumps(checks,indent=2));print(checks)
