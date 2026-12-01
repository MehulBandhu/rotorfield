"""Eight new error seeds; compare 4,096 and 16,384 particles without selecting a winner."""
import os
os.environ.setdefault('OPENBLAS_NUM_THREADS','1');os.environ.setdefault('OMP_NUM_THREADS','1')
import argparse,json,hashlib
import numpy as np
import pandas as pd
import ground_study as g
import ground_engine as e
import ground_kernel as base
from ground_launch_calibration import Launch
R=g.R

def run(shard,shards):
 out=R/'numerical';out.mkdir(exist_ok=True);d=e.load();routes=pd.read_csv(R/'routes.csv').set_index('mission');e.R=out;(out/'learning').mkdir(exist_ok=True);(out/'results').mkdir(exist_ok=True)
 meta=dict(ids=[4000,4007],lengths_km=[5,50],aiding=g.AIDS+['ground_body_launchcal'],particles=[4096,16384],runs=256,sources={n:hashlib.sha256((g.P/n).read_bytes()).hexdigest() for n in ['ground_numerical_checks.py','ground_launch_calibration.py','ground_engine.py','ground_kernel.py']});f=out/'PLAN.json'
 if f.exists():assert json.loads(f.read_text())['sources']==meta['sources']
 else:f.write_text(json.dumps(meta,indent=2))
 for mid in range(4000+shard,4008,shards):
  file=out/'results'/f'mission_{mid}.csv'
  if file.exists():continue
  b=g.extend(e.scenario(d,mid,25.,'reference'));row=routes.loc[3000+mid%100].to_dict();rows=[]
  for L in [5.,50.]:
   for aid in g.AIDS+['ground_body_launchcal']:
    c=g.context(b,row,L,'ground_body' if aid=='ground_body_launchcal' else aid,'numerical');c['save_learning']=False;e.gk=base
    if aid=='ground_body_launchcal':
     psi=c['heading'];hm=psi+c['hb'][0]+c['hnoise'][0];vg=25*np.array([np.sin(psi),np.cos(psi)])+c['wind'][0];vm=e.ground_observation(vg,psi,hm,c,0,1);e.gk=Launch(vm,c['windlaunch']*1000+c['air0']*1000-c['windnoise'])
    for ci in [0,2]:
     for N in [4096,16384]:
      r=e.fly(d,c,ci,N);r['aiding']=aid;rows.append(r)
  pd.DataFrame(rows).to_csv(file,index=False);print('Numerical mission',mid,flush=True)
 e.gk=base
if __name__=='__main__':
 p=argparse.ArgumentParser();p.add_argument('--shard',type=int,default=0);p.add_argument('--shards',type=int,default=1);a=p.parse_args();run(a.shard,a.shards)
