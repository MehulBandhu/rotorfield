"""Independent-region discrepancy calibration and a predeclared trust mask."""
import os
os.environ['OPENBLAS_NUM_THREADS']='1';os.environ['OMP_NUM_THREADS']='1'
import argparse,json,csv
import numpy as np
from scipy.ndimage import map_coordinates
from scipy.optimize import minimize_scalar
from design import R,CASES
from prepare_maps import filename
BINS=np.array([0,.200001,.400001,.800001,1.200001,1.600001,2.400001,3.200001,4.800001,8.000001,25.6])
NAMES=['small','wide','gaussian','empty']

def calibrate(shard,shards):
 jobs=[(case,name) for case in CASES for name in NAMES]
 for j,(case,name) in enumerate(jobs):
  if j%shards!=shard:continue
  out=R/'validation'/f'cal_c{case["id"]:02d}_{name}.json'
  if out.exists():continue
  ss=np.zeros(len(BINS)-1);base=ss.copy();nn=ss.copy();loaded=[]
  for geo in range(3):
   for rep in range(8):
    d=np.load(filename('cal',geo,rep,case['id']));h=d['hidden'];dep=d['depth'];amp=float(d['amplitude']);e=(d[name]-d['full'])/amp;flat=(d['full']-float(d['known_mean']))/amp
    for b in range(len(ss)):
     k=h&(dep>BINS[b])&(dep<=BINS[b+1]);ss[b]+=np.sum(e[k]**2);base[b]+=np.sum(flat[k]**2);nn[b]+=k.sum()
    if rep in [0,3,6]:loaded.append((e,h,dep))
  fallback=max(float(np.sqrt(ss.sum()/nn.sum())),float(np.sqrt(base.sum()/nn.sum())));sigma=np.sqrt(np.divide(ss,nn,out=np.full_like(ss,fallback*fallback),where=nn>0));sigma=np.maximum(sigma,1e-5);skill=1-np.divide(ss,base,out=np.ones_like(ss),where=base>0);trust=[];good=True
  for b in range(len(ss)):good=bool(good and nn[b]>0 and skill[b]>=.1);trust.append(good)
  sums={};axis=np.arange(255)/2;yy,xx=np.meshgrid(axis,axis,indexing='ij')
  for e,h,dep in loaded:
   ix=np.clip(np.searchsorted(BINS,dep,side='left')-1,0,len(sigma)-1);sg=np.where(h,sigma[ix],0.);ee=map_coordinates(e,[yy,xx],order=1,mode='nearest');sd=map_coordinates(sg,[yy,xx],order=1,mode='nearest');valid=sd>1e-8
   if name=='empty':valid &= ~h[np.minimum(127,np.floor(yy+.5).astype(int)),np.minimum(127,np.floor(xx+.5).astype(int))]
   u=np.divide(ee,sd,out=np.zeros_like(ee),where=valid);n=len(axis)
   for dy,dx in [(0,k) for k in [1,2,4,8,16,32]]+[(k,0) for k in [1,2,4,8,16,32]]+[(k,k) for k in [1,2,4,8,16]]:
    ya=slice(max(0,dy),min(n,n+dy));yb=slice(max(0,-dy),min(n,n-dy));xa=slice(max(0,dx),min(n,n+dx));xb=slice(max(0,-dx),min(n,n-dx));v=valid[ya,xa]&valid[yb,xb];a=u[ya,xa][v];b=u[yb,xb][v];key=round(np.hypot(dx,dy)*.1,6);aa,bb,ct=sums.get(key,(0.,0.,0));sums[key]=(aa+float(a@b),bb+float(.5*(a@a+b@b)),ct+len(a))
  pts=[(x,aa/bb,n) for x,(aa,bb,n) in sums.items() if bb>0 and n>100];positive=[p for p in pts if p[1]>.05]
  if positive:
   x=np.array([p[0] for p in positive]);rho=np.array([p[1] for p in positive]);ell=float(minimize_scalar(lambda ell:np.sum(((1+np.sqrt(3)*x/ell)*np.exp(-np.sqrt(3)*x/ell)-rho)**2),bounds=(.05,8.),method='bounded').x)
  else:ell=.05
  record=dict(case=case,name=name,bins=BINS.tolist(),relative_rms=sigma.tolist(),counts=nn.astype(int).tolist(),skill=skill.tolist(),trust=trust,matern_length_km=ell,correlation=pts,calibration_only=True);out.write_text(json.dumps(record,indent=2));print(case['id'],name,ell,trust,flush=True)

def combine():
 records={}
 for case in CASES:
  for name in NAMES:records[f'{name}_{case["id"]}']=json.loads((R/'validation'/f'cal_c{case["id"]:02d}_{name}.json').read_text())
 (R/'calibration.json').write_text(json.dumps(records,indent=2))
if __name__=='__main__':
 p=argparse.ArgumentParser();p.add_argument('--shard',type=int,default=0);p.add_argument('--shards',type=int,default=1);p.add_argument('--combine',action='store_true');a=p.parse_args();combine() if a.combine else calibrate(a.shard,a.shards)
