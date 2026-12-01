"""Extend cloud-size checks to 20 paired missions; no favorable count selection."""
import os
os.environ.setdefault('OPENBLAS_NUM_THREADS','1');os.environ.setdefault('OMP_NUM_THREADS','1')
import json,hashlib
import pandas as pd
import destination_sensitivity as ds
import destination_engine as e
R=ds.R
jobs={'baseline':{},'map_error_zero':{'map_error':0.},'wind_error_zero':{'wind':0.},'aiding_and_map':dict(heading=.25,gyro=.25,airspeed=.25,wind=.25,height=.2,map_error=.25)}
(R/'NUMERICAL_PLAN.json').write_text(json.dumps(dict(ids=[2000,2019],counts=[4096,16384],jobs=jobs,reason='Initial four-mission checks show individual particle sensitivity; extend to 20 independent error draws at existing sites. Never select particle count by favorable result.',source_sha256=hashlib.sha256((ds.P/'destination_checks_extended.py').read_bytes()).hexdigest()),indent=2))
d=e.load();rows=[]
old=pd.read_csv(R/'results/particle_checks.csv');rows.extend(old[old.particles.isin([4096,16384])].to_dict('records'))
for mid in range(2004,2020):
 b=e.scenario(d,mid,25.,'reference')
 for job,v in jobs.items():
  ctx=ds.variant(b,{**ds.DEFAULT,**v})
  for ci in [0,2]:
   for N in [4096,16384]:
    r=e.fly(d,ctx,ci,N);r['job']=job;rows.append(r)
 print('Extended numerical check',mid,flush=True)
a=pd.DataFrame(rows);assert len(a)==320;a.to_csv(R/'results/particle_checks_extended.csv',index=False)
