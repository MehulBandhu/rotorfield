"""Evaluate frozen uncertainty transfer; test residuals never refit the navigator."""
import numpy as np,pandas as pd,json
from design import R,CASES
from prepare_maps import filename,specs
cal=json.loads((R/'calibration.json').read_text());rows=[];cov={}
for region in ['cal','test']:
 for a,r,case in specs(region):
  cid=case['id'];d=np.load(filename(region,a,r,cid));h=d['hidden'];depth=d['depth'];amp=float(d['amplitude'])
  for name in ['small','wide','gaussian']:
   c=cal[f'{name}_{cid}'];ix=np.clip(np.searchsorted(c['bins'],depth,side='left')-1,0,len(c['relative_rms'])-1);sigma=np.array(c['relative_rms'])[ix]*amp;e=d[name]-d['full'];u=e/sigma;rows.append(dict(region=region,patch=a,mask_repeat=r,case=cid,method=name,visible_amplitude_nT=amp,field_rmse_nT=float(np.sqrt(np.mean(e[h]**2))),median_predicted_sigma_nT=float(np.median(sigma[h])),standardized_rmse=float(np.sqrt(np.mean(u[h]**2))),field95_coverage=float(np.mean(abs(e[h])<=1.95996398454*sigma[h]))))
   if cid in [0,3,6]:
    for shift in [1,2,4,8,16]:
     for dy,dx in [(0,shift),(shift,0)]:
      v=h[dy:,dx:]&h[:128-dy,:128-dx];x=u[dy:,dx:][v];y=u[:128-dy,:128-dx][v];key=(region,cid,name,shift*.2);ab,aa,bb,n=cov.get(key,(0.,0.,0.,0));cov[key]=(ab+float(x@y),aa+float(x@x),bb+float(y@y),n+len(x))
 D=pd.DataFrame(rows);D.to_csv(R/'uncertainty_transfer.csv',index=False);print('diagnostics',region,flush=True)
D.groupby(['region','case','method']).agg(n=('patch','size'),median_amplitude_nT=('visible_amplitude_nT','median'),median_field_rmse_nT=('field_rmse_nT','median'),median_sigma_nT=('median_predicted_sigma_nT','median'),median_standardized_rmse=('standardized_rmse','median'),mean_field95_coverage=('field95_coverage','mean')).reset_index().to_csv(R/'uncertainty_transfer_summary.csv',index=False)
cr=[]
for (region,cid,name,dist),(ab,aa,bb,n) in cov.items():cr.append(dict(region=region,case=cid,method=name,distance_km=dist,standardized_residual_corr=ab/np.sqrt(aa*bb) if aa*bb>0 else np.nan,pairs=n,calibrated_length_km=cal[f'{name}_{cid}']['matern_length_km']))
pd.DataFrame(cr).to_csv(R/'uncertainty_correlation_check.csv',index=False)
print(D[(D.region=='test')&(D.case==6)].groupby('method')[['median_predicted_sigma_nT','standardized_rmse','field95_coverage']].median().to_string())
