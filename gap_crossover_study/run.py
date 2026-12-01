"""Paired straight-flight missions, preserving gap and recovery losses explicitly."""
import os
os.environ['OPENBLAS_NUM_THREADS']='1';os.environ['OMP_NUM_THREADS']='1'
import argparse,json,time,sys,hashlib
import numpy as np,pandas as pd
from design import R,CASES
from prepare_maps import filename
from kernel import filt,point
METHODS=['full','empty','empty_skip','small','wide','safe','dr']

def inputs(row,z):
 mid=int(row.mission);theta=float(row.theta);u=np.array([np.cos(theta),np.sin(theta)]);t=np.arange(801.);truth=np.array([12.8,12.8])+(t*.025-10)[:,None]*u
 rng=np.random.default_rng([2026113013,mid]);bias=rng.normal(0,np.radians(2));sc=rng.normal(0,.02);bg=np.empty(801);bg[0]=rng.normal(0,np.radians(1));a=np.exp(-1/300)
 for k in range(1,801):bg[k]=a*bg[k-1]+rng.normal(0,np.radians(1)*np.sqrt(1-a*a))
 dd=np.vstack([np.zeros(2),np.diff(truth,axis=0)]);b=bias+bg;c=np.cos(b);s=np.sin(b);delta=np.column_stack([c*dd[:,0]+s*dd[:,1],-s*dd[:,0]+c*dd[:,1]])*(1+sc)+rng.normal(0,.0003,dd.shape);delta[0]=0;prefix=np.cumsum(delta,axis=0);lags=np.zeros((801,3,2));pts=lags.copy()
 for j,node in enumerate([-.3872983346207417,0,.3872983346207417]):
  tt=np.maximum(0,t-.275+node*.55)
  for axis in range(2):lags[:,j,axis]=prefix[:,axis]-np.interp(tt,t,prefix[:,axis]);pts[:,j,axis]=np.interp(tt,t,truth[:,axis])
 prior=truth[0]+rng.normal(0,.005,2);obs=rng.normal(0,.1,801);fr=np.random.default_rng([2026113014,mid]);freq=(1/.12725501317634969)*np.sqrt((1-fr.uniform(0,.995,512))**-2-1);ang=fr.uniform(0,2*np.pi,512);kx=freq*np.cos(ang);ky=freq*np.sin(ang);ph=fr.uniform(0,2*np.pi,512)
 for k in range(801):obs[k]+=sum(w*(point(z,*p)+20*np.sqrt(2/512)*np.cos(p[0]*kx+p[1]*ky+ph).sum()) for w,p in zip([5/18,8/18,5/18],pts[k]))
 assert np.isfinite(obs).all();return dict(t=t,truth=truth,delta=delta,lags=lags,obs=obs,prior=prior,distance=t*.025)

def config(d,method,cid,cal):
 if method in ['full','dr']:return d['full'],np.zeros((128,128)),np.zeros((128,128),bool),.5,0 if method=='dr' else 1
 name='empty' if method=='empty_skip' else 'wide' if method in ['safe','naive'] else method;c=cal[f'{name}_{cid}'];h=d['hidden'];idx=np.clip(np.searchsorted(c['bins'],d['depth'],side='left')-1,0,len(c['relative_rms'])-1);sigma=np.where(h,np.array(c['relative_rms'])[idx]*float(d['amplitude']),0.);mask=h.copy();mode=2 if name=='empty' else 1
 if method=='empty_skip':mode=3
 if method=='safe':mask=h&~np.array(c['trust'])[idx];mode=2
 if method=='naive':sigma[:]=0
 return d[name],sigma,mask,c['matern_length_km'],mode

def metrics(err,out,h,dep):
 valid=h.copy();valid[:80]=False # remove the first 2 km from primary in-gap scores, predeclared warm-up
 starts=np.where(~valid[:-1]&valid[1:])[0]+1;ends=np.where(valid[:-1]&~valid[1:])[0]+1;gap_rms=float(np.sqrt(np.mean(err[valid]**2))) if valid.any() else np.nan;gap_exit=float(np.mean(err[ends])) if len(ends) else np.nan;recovered=[];censored=0
 for end in ends:
  nextgap=np.where(valid[end:])[0];stop=end+int(nextgap[0]) if len(nextgap) else len(err);found=None
  for k in range(end,max(end,stop-9)):
   if np.all(err[k:k+10]<=100):found=k-end;break
  if found is None:censored+=1
  else:recovered.append(found)
 return dict(gap_rms_m=gap_rms,gap_exit_error_m=gap_exit,gap_peak_m=float(err[valid].max()) if valid.any() else np.nan,final_error_m=float(err[-1]),flight_rms_m=float(np.sqrt(np.mean(err**2))),coverage=float(np.mean(err<=out[:,2]*1000)),gap_coverage=float(np.mean(err[valid]<=out[valid,2]*1000)) if valid.any() else np.nan,wrong_confident_fraction=float(np.mean((err>200)&(out[:,2]*1000<100))),gap_fraction=float(valid.mean()),max_depth_km=float(dep[valid].max()) if valid.any() else 0.,gap_episodes=len(starts),observed_recoveries=len(recovered),censored_recoveries=censored,median_observed_recovery_s=float(np.median(recovered)) if recovered else np.nan,updates=int(out[-1,4]),mean_map_mass=float(out[1:,6].mean()),mean_inlier=float(out[out[:,5]>0,7].mean()) if (out[:,5]>0).any() else np.nan)

def run(shard,shards,audit=False,limit=100):
 plan=json.loads((R/'NAV_PLAN.json').read_text());N=65536 if audit else 16384;missions=pd.read_csv(R/'missions.csv');cal=json.loads((R/'calibration.json').read_text());ids=plan['audit_missions'] if audit else list(range(limit));dest=R/'audit' if audit else R/'results'
 for ii,mid in enumerate(ids):
  if ii%shards!=shard:continue
  outcsv=dest/f'm{mid:03d}_n{N}.csv'
  if outcsv.exists():continue
  start=time.monotonic();row=missions.set_index('mission').loc[mid];row.name='row';row['mission']=mid;z=np.load(filename('test',mid,0,0));data=inputs(row,z['full']);controls={};records=[]
  tmp=R/'inputs'/f'm{mid:03d}_n{N}.tmp.npz';np.savez_compressed(tmp,**data);tmp.replace(R/'inputs'/f'm{mid:03d}.npz')
  for case in CASES:
   cid=case['id'];d=np.load(filename('test',mid,0,cid));assert np.array_equal(d['full'],z['full']);xy=data['truth'];ij=np.clip(np.floor(xy/.2+.5).astype(int),0,127);h=d['hidden'][ij[:,1],ij[:,0]];dep=d['depth'][ij[:,1],ij[:,0]];gap=np.zeros(801)
   for k in range(1,801):gap[k]=gap[k-1]+.025 if h[k] else 0
   for method in METHODS+(['naive'] if audit else []):
    if method in controls:out=controls[method]
    else:
     field,sigma,mask,ell,mode=config(d,method,cid,cal);out=filt(field,sigma,mask,ell,data['t'],data['delta'],data['lags'],data['obs'],data['prior'],930000+mid,N,mode)
     if method in ['full','dr']:controls[method]=out.copy()
    err=np.linalg.norm(out[:,:2]-xy,axis=1)*1000;m=metrics(err,out,h,dep);m.update(mission=mid,site=int(row.site),geometry=case['geometry'],side_km=case['side_km'],case=cid,method=method,particles=N,max_gap_run_km=float(gap.max()));records.append(m)
    if (not audit) or mid in [0,50]:np.savez_compressed(R/'traces'/f'm{mid:03d}_c{cid:02d}_{method}_n{N}.npz',error=err.astype(np.float32),out=out.astype(np.float32),gap=gap.astype(np.float32),hidden=h,depth=dep.astype(np.float32))
  pd.DataFrame(records).to_csv(outcsv,index=False);print(mid,N,round(time.monotonic()-start,1),flush=True)
if __name__=='__main__':
 p=argparse.ArgumentParser();p.add_argument('--shard',type=int,default=0);p.add_argument('--shards',type=int,default=1);p.add_argument('--audit',action='store_true');p.add_argument('--limit',type=int,default=100);a=p.parse_args();run(a.shard,a.shards,a.audit,a.limit)
