"""Every predictor receives sparse observations only; truth stays in separate arrays."""
import argparse,json
import numpy as np,pandas as pd
from scipy.ndimage import distance_transform_edt
from scipy.interpolate import LinearNDInterpolator,NearestNDInterpolator
from settings import R,CASES,hidden
from mp.windows import normalise
from mp.gauss import Gauss
from mp import spectrum

def fit_spectrum():
 dest=R/'data/spectrum.npz'
 if dest.exists():return
 d=np.load(R/'data/train.npz');rng=np.random.default_rng(20261130023);corners=d['corners'];chosen=corners[rng.choice(len(corners),256,False)];p=[]
 for i,j in chosen:
  z=d['z'][i:i+128,j:j+128].astype(float);v,_,_=normalise(z,np.ones((128,128),bool));p.append(abs(np.fft.fft2(spectrum.periodic_part(v)))**2/128**2)
 ps=np.mean(p,axis=0);fx,fy=spectrum.freqs(128);fr=np.hypot(fx,fy);k=(fr>=3/25.6)&(fr<.4);slope=float(np.clip(-np.polyfit(np.log(fr[k]),np.log(ps[k]),1)[0],.5,8));S=spectrum.empirical_torus(ps,256,3/25.6,slope);np.savez_compressed(dest,S256=S)
def specs():
 cases=[]
 for region,ngeo,nrep in [('cal',6,8),('validation',3,4)]:
  cases.extend((region,g,r,c) for g in range(ngeo) for r in range(nrep) for c in CASES)
 cases.extend(('test',m,0,c) for m in range(100) for c in CASES);return cases
def filename(region,a,r,cid):return R/'maps'/f'{region}_{a:03d}_{r:02d}_c{cid:02d}.npz'
def base(shard,shards):
 D=np.load(R/'data/windows.npz');missions=pd.read_csv(R/'missions.csv').set_index('mission');gp=Gauss(np.load(R/'data/spectrum.npz')['S256'],workers=1,tol=1e-5,max_iter=2000);yy,xx=np.mgrid[:128,:128]
 for index,(region,a,r,case) in enumerate(specs()):
  if index%shards!=shard:continue
  dest=filename(region,a,r,case['id'])
  if dest.exists():continue
  if region=='test':row=missions.loc[a];site=int(row.site);theta=float(row.theta);phase=(float(row.phase_x),float(row.phase_y));center=(float(row.cx),float(row.cy));noise_id=20+site
  else:
   site=a;noise_id=(0 if region=='cal' else 10)+site;q=np.random.default_rng([20261130024,noise_id,r]);theta=float(q.uniform(0,2*np.pi));phase=q.random(2);center=(12.8,12.8)
  true=D[region][site].astype(float);noise=np.random.default_rng([20261130025,noise_id]).normal(0,1,true.shape);full=true+noise;h=hidden(case,theta,phase,center);known=~h;observed=np.where(known,full,np.nan);v,mu,amp=normalise(observed,known);g,info=gp.predict(v[None],known[None],True);g=np.where(known,observed,g[0]*amp+mu)
  xy=np.column_stack([xx[known],yy[known]]);target=np.column_stack([xx[h],yy[h]]);values=LinearNDInterpolator(xy,observed[known])(target);bad=~np.isfinite(values);values[bad]=NearestNDInterpolator(xy,observed[known])(target[bad]);linear=full.copy();linear[h]=values
  diffs=[]
  for ax in [0,1]:
   vals=np.diff(observed,axis=ax);ok=np.isfinite(vals);diffs.extend(abs(vals[ok]).tolist())
  grad=max(float(np.median(diffs))/.2,1.) if diffs else 1.
  np.savez_compressed(dest,full=full,truth200=true,observed=observed,hidden=h,depth=distance_transform_edt(h)*.2,linear=linear,gaussian=g,amplitude=amp,gradient=grad,known_mean=float(mu[0,0]),missing_fraction=float(h.mean()),gp_residual=info['max_rel_residual'],theta=theta,center=np.array(center))
  if index%21==0:print(region,a,r,flush=True)
def neural():
 import torch
 from mp import net
 torch.set_num_threads(1);dev='mps' if torch.backends.mps.is_available() else 'cpu';checkpoint=torch.load(R/'models/neural_best.pt',map_location=dev,weights_only=False);model=net.build().to(dev);model.load_state_dict(checkpoint['model']);model.eval();files=sorted((R/'maps').glob('*.npz'))
 with torch.no_grad():
  for start in range(0,len(files),32):
   paths=files[start:start+32];records=[dict(np.load(f)) for f in paths];inp=[]
   for d in records:v,_,_=normalise(d['observed'],~d['hidden']);inp.append(np.stack([v,d['hidden']]))
   x=torch.tensor(np.array(inp),dtype=torch.float32,device=dev);pred=model(x,torch.zeros(len(x),device=dev)).cpu().numpy()
   for j,(f,d) in enumerate(zip(paths,records)):
    d['neural']=np.where(d['hidden'],pred[j]*float(d['amplitude'])+float(d['known_mean']),d['observed'])
    for key,value in d.items():
     if isinstance(value,np.ndarray) and value.shape==(128,128) and value.dtype.kind=='f':d[key]=value.astype(np.float32)
    np.savez_compressed(f,**d)
   print('neural',min(start+32,len(files)),len(files),flush=True)
if __name__=='__main__':
 p=argparse.ArgumentParser();p.add_argument('stage',choices=['spectrum','base','neural']);p.add_argument('--shard',type=int,default=0);p.add_argument('--shards',type=int,default=1);a=p.parse_args();fit_spectrum() if a.stage=='spectrum' else base(a.shard,a.shards) if a.stage=='base' else neural()
