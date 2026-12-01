"""Condition ground-sensor calibration on one noisy pre-loss GNSS velocity."""
import os
os.environ.setdefault('OPENBLAS_NUM_THREADS','1');os.environ.setdefault('OMP_NUM_THREADS','1')
import argparse,json,hashlib,time
import numpy as np
import pandas as pd
import ground_study as g
import ground_engine as e
import ground_kernel as base
R=g.R/'launch_calibration'
class Launch:
 def __init__(self,measured_ground_ms,measured_gnss_ms):self.vm=measured_ground_ms.copy()*.001;self.gps=measured_gnss_ms.copy()*.001
 def initialize(self,center,N,seed,mode):
  S,w=base.initialize(center,N,seed,mode);cs=np.cos(S[:,2]);sn=np.sin(S[:,2]);sc=1+S[:,4];ve=(self.vm[0]*cs-self.vm[1]*sn)/sc;vn=(self.vm[0]*sn+self.vm[1]*cs)/sc
  # Unknown instantaneous body-sensor noise and compass white noise are marginalized, not supplied as true corrections.
  v=.0003**2+.0002**2+(np.linalg.norm(self.gps)*np.radians(.2))**2;ll=-.5*((ve-self.gps[0])**2+(vn-self.gps[1])**2)/v;ll-=ll.max();w=np.exp(ll);w/=w.sum();S[:,15]=np.log(np.maximum(w,1e-300));return S,w
 propagate=staticmethod(base.propagate);clean=staticmethod(base.clean)
def freeze():
 for p in [R,R/'results',R/'learning']:p.mkdir(exist_ok=True)
 sources={n:hashlib.sha256((g.P/n).read_bytes()).hexdigest() for n in ['ground_launch_calibration.py','ground_engine.py','ground_kernel.py','ground_study.py']};f=R/'PLAN.json'
 if f.exists():assert json.loads(f.read_text())['sources']==sources
 else:f.write_text(json.dumps(dict(description='Same 2% body-frame ground sensor and same compass/gyro, conditioned on one observed pre-loss GNSS ground velocity with 0.2m/s per-axis noise. No post-start GNSS. Prior conditioning alone; no changes to physical sensor errors.',runs=800,source_cohorts=['original','long'],lengths_km=[5,25,50],sources=sources),indent=2))
def run(shard,shards):
 freeze();d=e.load();routes=pd.read_csv(g.R/'routes.csv').set_index('mission');e.R=R
 for site in range(shard,100,shards):
  f=R/'results'/f'site_{site:03d}.csv'
  if f.exists():continue
  rows=[]
  for cohort,mid,lengths in [('original',1000+site,[5.]),('long',3000+site,[5.,25.,50.])]:
   b=g.extend(e.scenario(d,mid,25.,'reference'));row=routes.loc[mid].to_dict() if cohort=='long' else dict(theta=float(d['manifest'].set_index('route').loc[20+site,'theta']))
   for L in lengths:
    c=g.context(b,row,L,'ground_body',cohort);psi=c['heading'];hm=psi+c['hb'][0]+c['hnoise'][0];vg=25*np.array([np.sin(psi),np.cos(psi)])+c['wind'][0];vm=e.ground_observation(vg,psi,hm,c,0,1)
    # Recover the observed last-GNSS velocity used by the airspeed launch-wind calculation; independent wind-estimate error is removed, not true wind.
    gps_measured=c['windlaunch']*1000+c['air0']*1000-c['windnoise'];e.gk=Launch(vm,gps_measured)
    for ci in [0,2]:
     r=e.fly(d,c,ci,4096,'magnetic',dense=(site==0));r['aiding']='ground_body_launchcal';rows.append(r)
  pd.DataFrame(rows).to_csv(f.with_suffix('.partial'),index=False);f.with_suffix('.partial').replace(f);print('Launch calibration site',site,flush=True)
 e.gk=base
if __name__=='__main__':
 a=argparse.ArgumentParser();a.add_argument('--shard',type=int,default=0);a.add_argument('--shards',type=int,default=1);a=a.parse_args();run(a.shard,a.shards)
