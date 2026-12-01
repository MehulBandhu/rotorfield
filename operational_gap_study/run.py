"""Paired operational tests: immutable actual readings versus independently filled references."""
import os
os.environ['OPENBLAS_NUM_THREADS']='1';os.environ['OMP_NUM_THREADS']='1'
import argparse,json,time,hashlib
import numpy as np,pandas as pd
from settings import R,CASES
from prepare import filename
from calibrate import predict_sigma
from inputs import make
from kernel import filt
METHODS=['full','empty','empty_skip','linear','gaussian','neural','dr']
ORACLE_CASES=[0,3,6,13,16,20]
def config(d,method,case,cal):
 if method in ['full','dr']:return d['full'],np.zeros((128,128)),np.zeros((128,128),bool),np.array([.127255,.4,2.]),.3,0 if method=='dr' else 1
 if method in ['empty','empty_skip']:return d['observed'],np.zeros((128,128)),d['hidden'],np.array([.127255,.4,2.]),.3,3 if method=='empty_skip' else 2
 name='linear' if method in ['empty','empty_skip'] else 'neural' if method in ['oracle','pointwise_neural'] else method;c=cal[name];sigma=predict_sigma(d,c,case['geometry']);mode=3 if method=='empty_skip' else 2 if method=='empty' else 1
 return d['full'] if method=='oracle' else d[name],sigma,d['hidden'],np.array(c['lengths_km']),c['mix'],mode
def metrics(error,out,h,depth):
 valid=h.copy();valid[:80]=False;ends=np.where(valid[:-1]&~valid[1:])[0]+1;recovery=[];censored=0
 for end in ends:
  upcoming=np.where(valid[end:])[0];stop=end+int(upcoming[0]) if len(upcoming) else len(error);found=None
  for k in range(end,max(end,stop-9)):
   if np.all(error[k:k+10]<=100):found=k-end;break
  if found is None:censored+=1
  else:recovery.append(found)
 return dict(mean_posterior_mass_100m=float(np.mean(out[80:,9])),gap_posterior_mass_100m=float(np.mean(out[valid,9])) if valid.any() else np.nan,radius_ratio_q95=float(np.quantile(error[80:]/np.maximum(out[80:,2]*1000,1e-6),.95)),gap_rms_m=float(np.sqrt(np.mean(error[valid]**2))) if valid.any() else np.nan,gap_peak_m=float(error[valid].max()) if valid.any() else np.nan,final_error_m=float(error[-1]),flight_rms_m=float(np.sqrt(np.mean(error**2))),gap_coverage=float(np.mean(error[valid]<=out[valid,2]*1000)) if valid.any() else np.nan,coverage=float(np.mean(error<=out[:,2]*1000)),wrong_confident_fraction=float(np.mean((error>200)&(out[:,2]*1000<100))),hidden_epochs=int(valid.sum()),gap_exit_error_m=float(np.mean(error[ends])) if len(ends) else np.nan,max_depth_km=float(depth[valid].max()) if valid.any() else 0.,updates=int(out[-1,4]),observed_recoveries=len(recovery),censored_recoveries=censored,median_observed_recovery_s=float(np.median(recovery)) if recovery else np.nan)
def validation_rows():
 rows=[]
 for i in range(12):
  q=np.random.default_rng([20261130024,10+i%3,i//3]);rows.append(dict(mission=1000+i,site=i%3,theta=float(q.uniform(0,2*np.pi)),phase_x=float(q.random()),phase_y=float(q.random()),cx=12.8,cy=12.8))
 return pd.DataFrame(rows)
def run(shard,shards,audit=False,validation=False):
 cal=json.loads((R/'calibration.json').read_text());W=np.load(R/'data/windows.npz');region='validation' if validation else 'test';missions=validation_rows() if validation else pd.read_csv(R/'missions.csv');ids=list(range(12)) if validation else [0,9,18,27,36,45,54,63,72,81] if audit else list(range(100));N=(16384 if audit else 4096) if validation else int(json.loads((R/'NAV_PLAN.json').read_text())['audit_particles' if audit else 'particles']);dest=R/('validation/audit_results' if audit else 'validation/nav_results') if validation else R/('audit' if audit else 'results');dest.mkdir(exist_ok=True);radius_factors={} if validation else json.loads((R/'radius_calibration.json').read_text())['factors']
 if validation and audit:ids=[0,4,8,9]
 for pos,mid in enumerate(ids):
  if pos%shards!=shard:continue
  outcsv=dest/f'm{mid:03d}_n{N}.csv'
  if outcsv.exists():continue
  row=missions.iloc[mid] if validation else missions.set_index('mission').loc[mid];row=row.copy();row['mission']=int(row.mission) if validation else mid;site=int(row.site);noise_id=(10 if validation else 20)+site;data=make(row,W[region+'_native'][site],noise_id);controls={};records=[];start=time.monotonic()
  if not validation:
   path=R/'inputs'/f'm{mid:03d}.npz'
   if path.exists():
    old=np.load(path)
    for k,v in data.items():assert np.array_equal(v,old[k]),(mid,k)
   else:np.savez_compressed(path,**data)
  for case in CASES:
   cid=case['id'];rep=mid//3 if validation else 0;a=site if validation else mid;d=np.load(filename(region,a,rep,cid));ij=np.clip(np.floor(data['truth']/.2+.5).astype(int),0,127);h=d['hidden'][ij[:,1],ij[:,0]];dep=d['depth'][ij[:,1],ij[:,0]];gap=np.zeros(801)
   for k in range(1,801):gap[k]=gap[k-1]+.025 if h[k] else 0
   for method in METHODS+(['oracle','pointwise_neural'] if cid in ORACLE_CASES else []):
    if method in controls:out=controls[method]
    else:
     z,sigma,mask,lengths,mix,mode=config(d,method,case,cal);out=filt(z,sigma,mask,lengths,mix,data['t'],data['delta'],data['lags'],data['obs'],data['prior'],940000+int(row.mission),N,mode,cal['background']['sigma_nT'],0 if method=='pointwise_neural' else 1)
     assert np.isfinite(out).all(),(region,mid,cid,method)
     if method in ['full','dr']:controls[method]=out.copy()
    error=np.linalg.norm(out[:,:2]-data['truth'],axis=1)*1000;m=metrics(error,out,h,dep);factor=radius_factors.get(method,1.);valid=h.copy();valid[:80]=False;m.update(radius_scale=factor,cal_coverage=float(np.mean(error<=out[:,2]*1000*factor)),cal_gap_coverage=float(np.mean(error[valid]<=out[valid,2]*1000*factor)) if valid.any() else np.nan,cal_wrong_confident_fraction=float(np.mean((error>200)&(out[:,2]*1000*factor<100))));m.update(mission=mid,site=site,case=cid,geometry=case['geometry'],side_km=case['side_km'],method=method,particles=N,max_gap_run_km=float(gap.max()),mean_common_fill_sigma_nT=float(np.mean(out[:,7])));records.append(m)
    if not validation and (not audit or mid in [0,45]):np.savez_compressed(R/'traces'/f'm{mid:03d}_c{cid:02d}_{method}_n{N}.npz',error=error.astype(np.float32),out=out.astype(np.float32),hidden=h,depth=dep.astype(np.float32),gap=gap.astype(np.float32))
  pd.DataFrame(records).to_csv(outcsv,index=False);print(region,mid,N,round(time.monotonic()-start,1),flush=True)
if __name__=='__main__':
 p=argparse.ArgumentParser();p.add_argument('--shard',type=int,default=0);p.add_argument('--shards',type=int,default=1);p.add_argument('--audit',action='store_true');p.add_argument('--validation',action='store_true');a=p.parse_args();run(a.shard,a.shards,a.audit,a.validation)
