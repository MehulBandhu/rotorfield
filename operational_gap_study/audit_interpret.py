"""Describe ranking sensitivity on the same ten numerical-repeat routes."""
import numpy as np,pandas as pd
from settings import R,CASES
main=pd.read_csv(R/'tables/navigation_all.csv');audit=pd.read_csv(R/'tables/navigation_audit_all.csv');m=main[main.mission.isin(audit.mission.unique())].pivot(index=['mission','case'],columns='method',values='gap_rms_m');a=audit.pivot(index=['mission','case'],columns='method',values='gap_rms_m');rows=[]
for base in ['empty','empty_skip']:
 for method in ['linear','gaussian','neural']:
  for case in CASES:
   x=m.xs(case['id'],level='case');y=a.xs(case['id'],level='case');lo=np.log((x[method]+1)/(x[base]+1));hi=np.log((y[method]+1)/(y[base]+1));low=float(np.exp(lo.mean()));high=float(np.exp(hi.mean()));rows.append(dict(case=case['id'],geometry=case['geometry'],side_km=case['side_km'],method=method,baseline=base,n_routes=len(x),main_count_ratio=low,audit_count_ratio=high,aggregate_sign_changes=bool((low>1)!=(high>1)),median_abs_per_route_logratio_change=float(np.median(abs(hi-lo))),individual_route_sign_change_fraction=float(np.mean((lo>0)!=(hi>0)))))
out=pd.DataFrame(rows);out.to_csv(R/'tables/particle_audit_paired_ratios.csv',index=False);print(out.groupby(['baseline','method']).aggregate_sign_changes.sum().to_string());print('Neural vs partial, square cases:');print(out[(out.method=='neural')&(out.baseline=='empty')&(out.geometry=='square')][['side_km','main_count_ratio','audit_count_ratio','aggregate_sign_changes']].to_string(index=False))
