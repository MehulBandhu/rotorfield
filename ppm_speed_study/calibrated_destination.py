"""A calibration is reflected in priors, never an injected true state."""
import os
os.environ.setdefault('OPENBLAS_NUM_THREADS','1');os.environ.setdefault('OMP_NUM_THREADS','1')
import json,hashlib
import numpy as np
import pandas as pd
import destination_engine as e
import destination_sensitivity as ds
import field_kernel as fixed
import calibrated_kernel as ck
class Calibrated:
 def __init__(self,cfg):self.v=np.array([cfg[k] for k in ['heading','gyro','airspeed','wind','height','map_error','temporal']]+[cfg.get('launch_wind',1.)])
 def initialize(self,center,wind,N,seed,gyro_sd,air0):return ck.initialize(center,wind,N,seed,gyro_sd,air0,self.v)
 def propagate(self,S,air,dt,seed):return ck.propagate(S,air,dt,seed,self.v)
 point=staticmethod(fixed.point);at_height=staticmethod(fixed.at_height);update=staticmethod(fixed.update);estimate=staticmethod(fixed.estimate)
def run():
 plan={r['job']:r['cfg'] for r in ds.plan()};jobs=['calibrated_aiding','aiding_and_map','aiding_map_quiet_field'];meta=dict(jobs=jobs,mission_ids=[1000,1099],description='Improved heading/airspeed/height and launch wind calibration; original true weather and wind-process uncertainty unchanged. Launch wind error scale .25. Map/temporal targets follow each package. No true error is supplied to navigation.',source_hashes={n:hashlib.sha256((ds.P/n).read_bytes()).hexdigest() for n in ['calibrated_kernel.py','calibrated_destination.py']});(ds.R/'CALIBRATED_PLAN.json').write_text(json.dumps(meta,indent=2));d=e.load()
 # Nominal calibration must be bit-for-bit equivalent to the inherited filter.
 b=e.scenario(d,1000,25.,'reference')
 for ci in [0,2]:
  e.fk=fixed;r0=e.fly(d,b,ci);e.fk=Calibrated(ds.DEFAULT);r1=e.fly(d,b,ci);assert abs(r0['outbound_miss_m']-r1['outbound_miss_m'])<1e-8
 e.fk=fixed
 out=ds.R/'results/calibrated';out.mkdir(exist_ok=True)
 for mid in range(1000,1100):
  file=out/f'mission_{mid}.csv'
  if file.exists():continue
  b=e.scenario(d,mid,25.,'reference');rows=[]
  for job in jobs:
   cfg={**plan[job],'wind':1.,'launch_wind':.25};ctx=ds.variant(b,cfg);ctx['windlaunch']=ctx['windlaunch']+(.25-1)*b['windnoise']*.001;e.fk=Calibrated(cfg)
   assert np.array_equal(ctx['wind'],b['wind'])
   for ci in [0,2]:
    r=e.fly(d,ctx,ci);r.update(job=job,filter_calibration='updated_prior');rows.append(r)
  pd.DataFrame(rows).to_csv(file.with_suffix('.partial'),index=False);file.with_suffix('.partial').replace(file)
  if mid%10==0:print('Calibration companion',mid,flush=True)
 e.fk=fixed
if __name__=='__main__':run()
