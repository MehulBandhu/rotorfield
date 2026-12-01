"""Higher-count diagnostic after material 50 km sensitivity; preserve every count."""
import os
os.environ.setdefault('OPENBLAS_NUM_THREADS','1');os.environ.setdefault('OMP_NUM_THREADS','1')
import argparse,json,hashlib
import numpy as np
import pandas as pd
import ground_study as g
import ground_engine as e
import ground_kernel as base
from ground_launch_calibration import Launch
R=g.R/'high_count'
def run(shard,shards):
 for p in [R,R/'results',R/'learning']:p.mkdir(exist_ok=True)
 meta=dict(ids=[4000,4007],length_km=50,aiding=['ground_body','ground_body_launchcal'],particles=[32768,65536],runs=64,reason='The predeclared 4,096/16,384 audit exposed material long-body-ground sensitivity. Higher counts diagnose estimator approximation; no count is selected for favorable outcomes.',sources={n:hashlib.sha256((g.P/n).read_bytes()).hexdigest() for n in ['ground_high_particle.py','ground_engine.py','ground_kernel.py','ground_launch_calibration.py']});f=R/'PLAN.json'
 if f.exists():assert json.loads(f.read_text())['sources']==meta['sources']
 else:f.write_text(json.dumps(meta,indent=2))
 d=e.load();routes=pd.read_csv(g.R/'routes.csv').set_index('mission');e.R=R
 for mid in range(4000+shard,4008,shards):
  file=R/'results'/f'mission_{mid}.csv'
  if file.exists():continue
  b=g.extend(e.scenario(d,mid,25.,'reference'));c=g.context(b,routes.loc[3000+mid%100].to_dict(),50.,'ground_body','high_count');c['save_learning']=False;rows=[]
  for aid in ['ground_body','ground_body_launchcal']:
   e.gk=base
   if aid=='ground_body_launchcal':
    psi=c['heading'];hm=psi+c['hb'][0]+c['hnoise'][0];vg=25*np.array([np.sin(psi),np.cos(psi)])+c['wind'][0];e.gk=Launch(e.ground_observation(vg,psi,hm,c,0,1),c['windlaunch']*1000+c['air0']*1000-c['windnoise'])
   for ci in [0,2]:
    for N in [32768,65536]:
     r=e.fly(d,c,ci,N);r['aiding']=aid;rows.append(r)
  pd.DataFrame(rows).to_csv(file.with_suffix('.partial'),index=False);file.with_suffix('.partial').replace(file);print('Higher-count mission',mid,flush=True)
 e.gk=base
if __name__=='__main__':
 p=argparse.ArgumentParser();p.add_argument('--shard',type=int,default=0);p.add_argument('--shards',type=int,default=1);a=p.parse_args();run(a.shard,a.shards)
