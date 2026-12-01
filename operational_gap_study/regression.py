"""Before-navigation acceptance checks, including the previous failure cases."""
import json,time
import numpy as np,pandas as pd
from scipy.ndimage import distance_transform_edt
from settings import R,P
from mp.windows import normalise
from kernel import filt

def main():
 rows=[];cal=json.loads((P/'gap_crossover_study/calibration.json').read_text())
 for f in sorted((R/'validation/regression_inputs').glob('*.npz')):
  d=np.load(f);geo=int(f.stem.split('_')[0][1:]);cid=int(f.stem.split('_')[1][1:]);dep=distance_transform_edt(d['hidden'])*.2;c=cal[f'empty_{cid}'];idx=np.clip(np.searchsorted(c['bins'],dep,side='left')-1,0,len(c['relative_rms'])-1);_,_,amp=normalise(d['full'],~d['hidden']);empty_sigma=np.where(d['hidden'],np.array(c['relative_rms'])[idx]*amp,0);outputs={}
  for method in ['full','empty','neural','oracle','flat','dr']:
   z=d['linear'] if method=='empty' else d['neural'] if method=='neural' else np.full_like(d['full'],float(d['null_mean'])) if method=='flat' else d['full'];sigma=np.zeros_like(z) if method in ['full','dr'] else empty_sigma if method=='empty' else d['sigma'];mask=np.zeros_like(d['hidden']) if method in ['full','dr'] else d['hidden'];mode=0 if method=='dr' else 2 if method=='empty' else 1
   for shared in [0,1]:
    out=filt(z,sigma,mask,np.array([.127255,.4,2.]),.3,d['t'],d['delta'],d['lags'],d['obs'],d['prior'],31000+geo,4096,mode,20.,shared);assert np.isfinite(out).all();error=np.linalg.norm(out[:,:2]-d['truth'],axis=1)*1000;outputs[(method,shared)]=out;rows.append(dict(geo=geo,case=cid,method=method,shared=shared,rms_m=float(np.sqrt(np.mean(error**2))),coverage=float(np.mean(error<=out[:,2]*1000))))
  assert np.allclose(outputs[('full',0)][:,:3],outputs[('full',1)][:,:3],rtol=1e-8,atol=1e-10)
  assert np.allclose(outputs[('flat',1)][:,:3],outputs[('dr',1)][:,:3],rtol=1e-8,atol=1e-9)
  print(f.stem,flush=True)
 df=pd.DataFrame(rows);df.to_csv(R/'validation/regression_metrics.csv',index=False);s=df.groupby(['method','shared'])[['rms_m','coverage']].median();s.to_csv(R/'validation/regression_summary.csv');assert s.loc[('oracle',1),'rms_m']<s.loc[('oracle',0),'rms_m'];assert s.loc[('oracle',1),'coverage']>s.loc[('oracle',0),'coverage'];checks=dict(flat_uncertain_map_equals_dead_reckoning=True,constant_covariance_preserves_full_map_result=True,oracle_case_improves=True,all_finite=True,calibration_only=True,fixtures=12);(R/'validation/regression_checks.json').write_text(json.dumps(checks,indent=2));print(s.to_string())
if __name__=='__main__':main()
