"""Freeze parameters from development validation before reserved test outcomes."""
import json,hashlib
from datetime import datetime,timezone
import numpy as np,pandas as pd
from settings import R
assert not list((R/'results').glob('*.csv')),'Reserved outcomes already exist'
a=pd.concat([pd.read_csv(p) for p in (R/'validation/nav_results').glob('*.csv')]);b=pd.concat([pd.read_csv(p) for p in (R/'validation/audit_results').glob('*.csv')]);assert len(a)==1908 and len(b)==636
m=a.merge(b,on=['mission','case','method'],suffixes=('_base','_audit'));m['absolute_gap_rms_change_m']=abs(m.gap_rms_m_base-m.gap_rms_m_audit);d=m.groupby('method').absolute_gap_rms_change_m.median().to_dict();oper=['full','empty','empty_skip','linear','gaussian','neural'];N=16384 if max(d[k] for k in oper)>20 else 8192
factors={k:max(1.,float(np.quantile(v.radius_ratio_q95,.9))) for k,v in b.groupby('method')}
(R/'radius_calibration.json').write_text(json.dumps(dict(factors=factors,source='Four higher-particle development-validation missions; inflation only. Empirical radii, not exact posterior quantiles.',rule=json.loads((R/'VALIDATION_PLAN.json').read_text())['uncertainty_radius']),indent=2))
m.to_csv(R/'validation/particle_audit.csv',index=False)
plan=dict(frozen_utc=datetime.now(timezone.utc).isoformat(),particles=N,audit_particles=N*4,validation_median_absolute_gap_rms_change_m=d,main_missions=100,cases=21,summary_rows=15900,unique_filter_runs=11900,audit_missions=[0,9,18,27,36,45,54,63,72,81],diagnostic_cases=[0,3,6,13,16,20],statistical_plan=json.loads((R/'VALIDATION_PLAN.json').read_text()),hashes={})
for p in [R/name for name in ['settings.py','setup.py','train.py','prepare.py','calibrate.py','kernel.py','inputs.py','run.py','checks.py','regression.py','freeze_plan.py','analyze.py']]+[R/'models/neural_best.pt',R/'calibration.json',R/'radius_calibration.json',R/'missions.csv',R/'data/windows.npz',R/'PROTOCOL_REVISION.json',R/'VALIDATION_PLAN.json']:
 plan['hashes'][str(p.relative_to(R))]=hashlib.sha256(p.read_bytes()).hexdigest()
(R/'NAV_PLAN.json').write_text(json.dumps(plan,indent=2));print(json.dumps(dict(particles=N,validation_change=d,radius_factors=factors),indent=2))
