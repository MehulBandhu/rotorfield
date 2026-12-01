"""Visible-only references; neural predictions are added after training is frozen."""
import os
os.environ['OPENBLAS_NUM_THREADS']='1';os.environ['OMP_NUM_THREADS']='1'
import argparse,json,time
import numpy as np,pandas as pd
from scipy.ndimage import distance_transform_edt
from scipy.interpolate import LinearNDInterpolator,NearestNDInterpolator
from design import R,CASES,hidden
from mp.gauss import Gauss
from mp.windows import normalise

def specs(region):
 if region=='cal':return [(g,r,c) for g in range(3) for r in range(8) for c in CASES]
 return [(m,0,c) for m in range(100) for c in CASES]

def filename(region,a,r,cid):return R/'maps'/f'{region}_{a:03d}_{r:02d}_c{cid:02d}.npz'

def base(shard,shards):
 data=np.load(R/'data/navigation_windows.npz');missions=pd.read_csv(R/'missions.csv').set_index('mission');gauss=Gauss(np.load(R/'data/spectrum.npz')['S256'],workers=1,tol=1e-5,max_iter=2000);yy,xx=np.mgrid[:128,:128]
 for region in ['cal','test']:
  for j,(a,r,case) in enumerate(specs(region)):
   if j%shards!=shard:continue
   out=filename(region,a,r,case['id'])
   if out.exists():continue
   if region=='cal':
    q=np.random.default_rng([2026113011,a,r]);theta=q.uniform(0,2*np.pi);phase=q.random(2);z=data['cal'][a].astype(float)
   else:
    row=missions.loc[a];theta=row.theta;phase=(row.phase_x,row.phase_y);z=data['test'][int(row.site)].astype(float)
   h=hidden(case,theta,phase);known=~h;yn,mu,amp=normalise(z,known);gp,info=gauss.predict(yn[None],known[None],True);gp=np.where(h,gp[0]*amp+mu,z);xy=np.column_stack([xx[known],yy[known]]);targets=np.column_stack([xx[h],yy[h]]);values=LinearNDInterpolator(xy,z[known])(targets);bad=~np.isfinite(values);values[bad]=NearestNDInterpolator(xy,z[known])(targets[bad]);linear=z.copy();linear[h]=values
   np.savez_compressed(out,full=z,hidden=h,depth=distance_transform_edt(h)*.2,amplitude=amp,known_mean=mu[0,0],gaussian=gp,empty=linear,gaussian_residual=info['max_rel_residual'],theta=theta)
   if j%17==0:print(region,a,r,flush=True)

def neural():
 import torch,sys
 from mp import net
 torch.set_num_threads(1);dev='mps' if torch.backends.mps.is_available() else 'cpu';models={}
 paths={'small':R.parent/'checkerboard_study/models/best_711.pt','wide':R/'models/wide_best.pt'}
 for name,f in paths.items():
  c=torch.load(f,map_location=dev,weights_only=False);m=net.build().to(dev);m.load_state_dict(c['model']);m.eval();models[name]=m
 files=sorted((R/'maps').glob('*.npz'))
 with torch.no_grad():
  for start in range(0,len(files),32):
   chosen=files[start:start+32];records=[dict(np.load(f)) for f in chosen];inp=[]
   for d in records:
    yn,_,_=normalise(d['full'],~d['hidden']);inp.append(np.stack([yn,d['hidden']]))
   x=torch.tensor(np.array(inp),dtype=torch.float32,device=dev)
   for name,m in models.items():
    p=m(x,torch.zeros(len(x),device=dev)).cpu().numpy()
    for j,d in enumerate(records):d[name]=np.where(d['hidden'],p[j]*float(d['amplitude'])+float(d['known_mean']),d['full'])
   for f,d in zip(chosen,records):np.savez_compressed(f,**d)
   print('Predicted',min(start+32,len(files)),len(files),dev,flush=True)
if __name__=='__main__':
 p=argparse.ArgumentParser();p.add_argument('stage',choices=['base','neural']);p.add_argument('--shard',type=int,default=0);p.add_argument('--shards',type=int,default=1);a=p.parse_args();base(a.shard,a.shards) if a.stage=='base' else neural()
