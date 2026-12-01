"""One 50 km Z-path control for the two body-ground operational cases."""
import os
os.environ.setdefault('OPENBLAS_NUM_THREADS','1');os.environ.setdefault('OMP_NUM_THREADS','1')
import json,hashlib,argparse
import numpy as np
import pandas as pd
import ground_study as g
import ground_z_engine as e
import ground_kernel as base
from ground_launch_calibration import Launch
from legacy_route_geometry import fillet_path,correct_length
R=g.R/'z_control'
def path(A,theta,sign=1):
 u=np.array([np.cos(theta),np.sin(theta)]);n=sign*np.array([-u[1],u[0]]);v=np.array([A,A+15*u,A+15*u+20*n,A+30*u+20*n]);v=correct_length(v,50.);x,y,s=fillet_path(v,step=.005);xy=np.column_stack([x,y]);delta=np.diff(xy,axis=0);angles=np.arctan2(delta[:,1],delta[:,0]);change=np.abs((np.diff(angles)+np.pi)%(2*np.pi)-np.pi);keep=np.r_[True,change>1e-7,True];coarse=xy[keep];assert abs(np.linalg.norm(np.diff(coarse,axis=0),axis=1).sum()-np.linalg.norm(np.diff(xy,axis=0),axis=1).sum())<1e-7;return coarse,float(s[-1])
def select(d,row):
 A=np.array([row.A_x,row.A_y]);theta0=row.theta
 for off in [0]+[x*s*np.pi/36 for x in range(1,37) for s in [1,-1]]:
  for sign in [1,-1]:
   xy,L=path(A,theta0+off,sign);ii=np.floor(xy[:,1]/.0375).astype(int);jj=np.floor(xy[:,0]/.0375).astype(int);good=True
   for di,dj in [(-7,-7),(-7,7),(7,-7),(7,7),(0,0)]:
    y=ii+di;x=jj+dj
    if np.any(y<0) or np.any(x<0) or np.any(y>=d['z'].shape[0]-1) or np.any(x>=d['z'].shape[1]-1):good=False;break
    if not all(np.isfinite(d['z'][y+dy,x+dx]).all() and np.isfinite(d['fmap'][y+dy,x+dx]).all() for dy,dx in [(0,0),(0,1),(1,0),(1,1)]):good=False;break
   if good:return dict(mission=int(row.mission),theta=theta0+off,delta_from_straight_deg=float(np.degrees(off)),turn_sign=sign,nominal_path_km=L)
 raise RuntimeError('No Z path from site')
def freeze():
 for p in [R,R/'results',R/'learning']:p.mkdir(exist_ok=True)
 sources={n:hashlib.sha256((g.P/n).read_bytes()).hexdigest() for n in ['ground_z_route.py','ground_z_engine.py','legacy_route_geometry.py','ground_launch_calibration.py','ground_engine.py','ground_kernel.py','ground_study.py']};p=R/'PLAN.json'
 if p.exists():assert json.loads(p.read_text())['sources']==sources
 else:
  d=e.load();straight=pd.read_csv(g.R/'routes.csv');rows=[select(d,row) for row in straight.itertuples()];pd.DataFrame(rows).to_csv(R/'routes.csv',index=False);p.write_text(json.dumps(dict(description='50 km nominal Z path, 15/20/15 km legs with 300 m rounded corners and final-leg length correction; same geographic starts, field and weather seeds as straight long cohort. Map coverage only selects turn sign/heading; no outcome selection.',main_aiding=['ground_body','ground_body_launchcal'],runs=600,magnetic=400,dr=100,oracle=100,nominal_length_km=50,sources=sources),indent=2))
def run(shard,shards):
 freeze();d=e.load();routes=pd.read_csv(R/'routes.csv').set_index('mission');e.R=R
 for site in range(shard,100,shards):
  f=R/'results'/f'site_{site:03d}.csv'
  if f.exists():continue
  mid=3000+site;b=g.extend(e.scenario(d,mid,25.,'reference'));row=routes.loc[mid];c=g.context(b,row.to_dict(),50.,'ground_body','z_control');c['out'],L=path(c['gps'],row.theta,int(row.turn_sign));assert abs(L-50)<.01;c['B']=c['out'][-1].copy();c['save_learning']=False;rows=[]
  for aid in ['ground_body','ground_body_launchcal']:
   e.gk=base
   if aid=='ground_body_launchcal':
    psi=c['heading'];hm=psi+c['hb'][0]+c['hnoise'][0];vg=25*np.array([np.sin(psi),np.cos(psi)])+c['wind'][0];e.gk=Launch(e.ground_observation(vg,psi,hm,c,0,1),c['windlaunch']*1000+c['air0']*1000-c['windnoise'])
   for ci in [0,2]:
    tagged={**c,'cohort':'z_'+aid};r=e.fly(d,tagged,ci,4096,'magnetic',dense=site==0);r['aiding']=aid;r['cohort']='z_control';rows.append(r)
  e.gk=base;rows.append(e.fly(d,c,0,4096,'dr',dense=site==0));rows.append(e.fly(d,c,0,4096,'truth',dense=site==0));pd.DataFrame(rows).to_csv(f.with_suffix('.partial'),index=False);f.with_suffix('.partial').replace(f);print('Z site',site,flush=True)
if __name__=='__main__':
 p=argparse.ArgumentParser();p.add_argument('--shard',type=int,default=0);p.add_argument('--shards',type=int,default=1);a=p.parse_args();run(a.shard,a.shards)
