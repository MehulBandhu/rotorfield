"""Paired closed-loop ground-velocity study, with map-only route selection."""
import os
os.environ.setdefault('OPENBLAS_NUM_THREADS','1');os.environ.setdefault('OMP_NUM_THREADS','1')
import argparse,json,hashlib,time
from pathlib import Path
import numpy as np
import pandas as pd
import ground_engine as e
from fl.aircraft import DRModel
P=Path(__file__).resolve().parent;R=e.R;AIDS=['air','ground_body','ground_course_1pct'];NMAX=51202

def extend_ou(last,n,sd,tau,rng):
 a=np.exp(-e.DT/tau);z=np.empty(n);v=last
 for k in range(n):v=a*v+rng.normal(0,sd*np.sqrt(1-a*a));z[k]=v
 return z

def extend(b):
 n0=len(b['t']);n=NMAX-n0;c={**b};t=np.arange(NMAX)*e.DT;c['t']=t
 def rng(k):return np.random.default_rng([20261130,b['mid'],k])
 for key,sd,tau in [('slow',1,600),('gust',.5,5)]:
  c[key]=np.vstack([b[key],np.column_stack([extend_ou(b[key][-1,j],n,sd,tau,rng(10+j+(0 if key=='slow' else 2))) for j in range(2)])])
 c['wind']=np.vstack([b['wind'],b['steady']+c['slow'][n0:]+c['gust'][n0:]])
 rw=b['hb'][-1]-b['hb0']-b['drift']*b['t'][-1];c['hb']=np.r_[b['hb'],b['hb0']+b['drift']*t[n0:]+rw+np.cumsum(rng(20).normal(0,np.radians(.35)/60*np.sqrt(e.DT),n))]
 c['va']=np.r_[b['va'],b['speed']*(1+b['scale'])+extend_ou(b['va'][-1]-b['speed']*(1+b['scale']),n,.5,1,rng(21))]
 c['hnoise']=np.r_[b['hnoise'],rng(22).normal(0,np.radians(.2),n)]
 c['barobias']=np.r_[b['barobias'],extend_ou(b['barobias'][-1],n,5,600,rng(23))]
 ctrl=b['height'][-1]-20+b['barobias'][-1];hc=extend_ou(ctrl,n,3,30,rng(24));c['height']=np.r_[b['height'],20-c['barobias'][n0:]+hc];c['baro']=np.r_[b['baro'],20+hc+rng(25).normal(0,.2,n)]
 daily=b['diurnal'][-1]-b['diurnalrate']*b['t'][-1];c['diurnal']=np.r_[b['diurnal'],extend_ou(daily,n,5,1800,rng(26))+b['diurnalrate']*t[n0:]];c['gyro_noise']=np.vstack([b['gyro_noise'],rng(27).normal(0,.1,(n,2))])
 for key in ['t','hb','va','hnoise','barobias','height','baro','diurnal','wind','gyro_noise']:
  np.testing.assert_array_equal(c[key][:n0],b[key],err_msg=key)
 r=rng(30);c['ground_scale']=r.normal(0,.02);c['ground_noise']=np.column_stack([e.ou(r,NMAX,.3,.5),e.ou(r,NMAX,.3,.5)])
 r=rng(31);bh,sc=DRModel(.01).draw(r,t);c['bridge_heading']=bh;c['bridge_scale']=sc;c['bridge_speed_noise']=e.ou(r,NMAX,.05,.5);c['bridge_course_noise']=e.ou(r,NMAX,np.radians(.2),.5)
 return c

def route(d,mid):
 r=d['manifest'].set_index('route').loc[20+mid%100];u=np.array([np.cos(r.theta),np.sin(r.theta)]);A=np.array([r.center_x_km,r.center_y_km])-2.5*u
 for off in [0]+[x*s*np.pi/36 for x in range(1,37) for s in [1,-1]]:
  theta=r.theta+off;v=np.array([np.cos(theta),np.sin(theta)]);n=np.array([-v[1],v[0]]);xy=A+np.linspace(0,50,1335)[:,None]*v;good=True
  for side in [-.25,0,.25]:
   ii=np.floor((xy[:,1]+side*n[1])/.0375).astype(int);jj=np.floor((xy[:,0]+side*n[0])/.0375).astype(int)
   if np.any(ii<0) or np.any(jj<0) or np.any(ii>=d['z'].shape[0]-1) or np.any(jj>=d['z'].shape[1]-1):good=False;break
   if not (np.isfinite(d['z'][ii,jj])&np.isfinite(d['z'][ii+1,jj+1])&np.isfinite(d['fmap'][ii,jj])).all():good=False;break
  if good:return dict(mission=mid,theta=float(theta),adjustment_deg=float(np.degrees(off)),A_x=float(A[0]),A_y=float(A[1]),cluster=str(r.cluster))
 raise RuntimeError('No 50 km map-supported straight route from site '+str(mid))

def context(b,row,L,aid,cohort):
 c={**b,'length_km':L,'cohort':cohort,'aiding':aid,'save_learning':cohort=='long' and L==50}
 theta=row['theta'];u=np.array([np.cos(theta),np.sin(theta)]);c['u']=u;c['heading']=np.arctan2(u[0],u[1]);c['B']=b['gps']+L*u;c['out']=np.array([b['gps'],c['B']]);c['back']=np.array([c['B'],b['gps']]);c['budget']=2.5*L*1000/25+120
 # Last GNSS wind calibration uses the new air heading, with the same noise draws.
 h=c['heading']+b['hb'][0]+b['hnoise'][0];air0=b['va'][0]*np.array([np.sin(h),np.cos(h)])*.001;c['air0']=air0
 old_u=np.array([np.sin(b['heading']),np.cos(b['heading'])]);c['windlaunch']=b['windlaunch']+25*(u-old_u)*.001-(air0-b['air0'])
 return c

def freeze():
 for path in [R,R/'results',R/'learning',R/'figures',R/'tmp']:path.mkdir(exist_ok=True)
 files=['ground_engine.py','ground_kernel.py','ground_study.py','field_kernel.py','ppm_waveform.py','realistic_navigation/results/route_manifest.csv','realistic_navigation/results/waveform_calibration.csv'];sources={n:hashlib.sha256((P/n).read_bytes()).hexdigest() for n in files};path=R/'PLAN.json'
 if path.exists():assert json.loads(path.read_text())['sources']==sources,'Frozen model changed'
 else:
  d=e.load();rows=[route(d,mid) for mid in range(3000,3100)];pd.DataFrame(rows).to_csv(R/'routes.csv',index=False);path.write_text(json.dumps(dict(created='2026-11-28',original_ids=[1000,1099],long_ids=[3000,3099],lengths_km=[5,25,50],airspeed_ms=25,aiding=AIDS,particles=4096,main_runs=4000,magnetic_runs=2400,controls=1600,map_only_directions_adjusted=sum(abs(r['adjustment_deg'])>1e-6 for r in rows),original_5km_heading_unchanged=True,height_support_m=[0,40],ground_sensor=dict(frame='body forward/right',scale_sigma=.02,noise_sigma_ms_per_axis=.3,sampling_hz=10,noise_ou_tau_s=.5,heading='same 2 deg initial +10 deg/h drift +.35deg/sqrt(h) ARW as airspeed case'),optimistic_bridge=dict(model='fl.aircraft.DRModel(0.01)',noise_sampling='10 Hz with 0.5 s OU for same long-run diffusion as original 1 Hz white noise',speed_white_sigma_ms=.05,course_white_sigma_deg=.2),sources=sources),indent=2))
 return json.loads(path.read_text())

def check():
 import destination_engine as old
 d=e.load();b0=e.scenario(d,1000,25.,'reference');b=extend(b0);theta=np.arctan2(np.cos(b0['heading']),np.sin(b0['heading']));row=dict(theta=theta);ctx=context(b,row,5.,'air','original');oldctx=old.scenario(d,1000,25.,'reference')
 for ci in [0,2]:
  r=e.fly(d,ctx,ci);ref=old.fly(d,oldctx,ci);assert abs(r['outbound_miss_m']-ref['outbound_miss_m'])<1e-8,(r,ref)
 # Noiseless body sensor recovers a wind-influenced vector, in any heading.
 for psi in [0,.7,2.5]:
  c={**b,'ground_scale':0.,'ground_noise':np.zeros((1,2))};v=np.array([18.,8.]);got=e.ground_observation(v,psi,psi,c,0,1);np.testing.assert_allclose(got,v,atol=1e-12)
  bias=.1;c['ground_scale']=.02;got=e.ground_observation(v,psi,psi+bias,c,0,1);recovered=np.array([got[0]*np.cos(bias)-got[1]*np.sin(bias),got[0]*np.sin(bias)+got[1]*np.cos(bias)])/1.02;np.testing.assert_allclose(recovered,v,atol=1e-12)
 for aid in AIDS:
  c=context(b,row,5.,aid,'original');r=e.fly(d,c,0,4096,'truth');assert r['outbound_miss_m']<=20
 (R/'checks.json').write_text(json.dumps(dict(unchanged_air_5km_exact=True,time_prefix_exact=True,body_velocity_wind_rotation_recovery=True,oracle_destination_within20m=True),indent=2));print('Timing/kinematics/legacy checks passed',flush=True)

def run(shard,shards):
 freeze();assert (R/'checks.json').exists();d=e.load();routes=pd.read_csv(R/'routes.csv').set_index('mission')
 for site in range(shard,100,shards):
  f=R/'results'/f'site_{site:03d}.csv'
  if f.exists():continue
  start=time.monotonic();rows=[]
  for cohort,mid,lengths in [('original',1000+site,[5.]),('long',3000+site,[5.,25.,50.])]:
   b=extend(e.scenario(d,mid,25.,'reference'));row=routes.loc[mid].to_dict() if cohort=='long' else dict(theta=float(d['manifest'].set_index('route').loc[20+site,'theta']))
   for L in lengths:
    for aid in AIDS:
     c=context(b,row,L,aid,cohort)
     for ci in [0,2]:rows.append(e.fly(d,c,ci,4096,'magnetic',dense=(site==0)))
     rows.append(e.fly(d,c,0,4096,'dr',dense=(site==0)))
    rows.append(e.fly(d,context(b,row,L,'air',cohort),0,4096,'truth',dense=(site==0)))
  pd.DataFrame(rows).to_csv(f.with_suffix('.partial'),index=False);f.with_suffix('.partial').replace(f);print('Site',site,len(rows),'runs',round(time.monotonic()-start,1),'s',flush=True)
if __name__=='__main__':
 p=argparse.ArgumentParser();p.add_argument('stage',choices=['check','run']);p.add_argument('--shard',type=int,default=0);p.add_argument('--shards',type=int,default=1);a=p.parse_args();freeze();check() if a.stage=='check' else run(a.shard,a.shards)
