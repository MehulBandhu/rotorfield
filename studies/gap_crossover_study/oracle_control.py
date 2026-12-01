"""Exploratory oracle-mean control: isolate uncertainty effects from fill-value error."""
import argparse,json,time,concurrent.futures,subprocess,os,hashlib,datetime
import numpy as np,pandas as pd
from design import R,CASES
from prepare_maps import filename
from run import config,metrics
from kernel_fast import filt
IDS=[0,3,6,13,16]
def mission(mid,audit=False):
 N=65536 if audit else 16384;dest=R/'oracle_results';dest.mkdir(exist_ok=True);outcsv=dest/f'm{mid:03d}_n{N}.csv'
 if outcsv.exists():return
 data=np.load(R/'inputs'/f'm{mid:03d}.npz');cal=json.loads((R/'calibration.json').read_text());records=[];row=pd.read_csv(R/'missions.csv').set_index('mission').loc[mid]
 for cid in IDS:
  d=np.load(filename('test',mid,0,cid));_,sigma,mask,ell,mode=config(d,'wide',cid,cal);out=filt(d['full'],sigma,mask,ell,data['t'],data['delta'],data['lags'],data['obs'],data['prior'],930000+mid,N,mode);xy=data['truth'];err=np.linalg.norm(out[:,:2]-xy,axis=1)*1000;ij=np.clip(np.floor(xy/.2+.5).astype(int),0,127);h=d['hidden'][ij[:,1],ij[:,0]];dep=d['depth'][ij[:,1],ij[:,0]];m=metrics(err,out,h,dep);m.update(mission=mid,site=int(row.site),case=cid,geometry=CASES[cid]['geometry'],side_km=CASES[cid]['side_km'],method='oracle_mean',particles=N);records.append(m)
  if mid in [0,50]:np.savez_compressed(R/'traces'/f'm{mid:03d}_c{cid:02d}_oracle_mean_n{N}.npz',error=err.astype(np.float32),out=out.astype(np.float32),hidden=h,depth=dep.astype(np.float32))
 pd.DataFrame(records).to_csv(outcsv,index=False)
def driver():
 while not (R/'verification.json').exists():time.sleep(10)
 py='/Users/mehulbandhu/Projects/orca-magnav-drive/.venv/bin/python';env=dict(os.environ,OPENBLAS_NUM_THREADS='1',OMP_NUM_THREADS='1');tasks=[(mid,True) for mid in [0,10,20,30,40,50,60,70,80,90]]+[(mid,False) for mid in range(100)]
 def task(spec):
  mid,audit=spec;cmd=[py,str(R/'oracle_control.py'),'--mission',str(mid)]+(['--audit'] if audit else []);subprocess.run(cmd,env=env,check=True,stdout=subprocess.DEVNULL);return spec
 with concurrent.futures.ThreadPoolExecutor(max_workers=8) as ex:
  for i,f in enumerate(concurrent.futures.as_completed([ex.submit(task,x) for x in tasks])):print('Oracle task',i+1,len(tasks),f.result(),flush=True)
 df=pd.concat([pd.read_csv(f) for f in sorted((R/'oracle_results').glob('*.csv'))],ignore_index=True);assert len(df)==550;df.to_csv(R/'oracle_metrics.csv',index=False);df.groupby(['particles','case']).agg(n=('mission','size'),median_gap_rms_m=('gap_rms_m','median'),median_final_m=('final_error_m','median'),gap_coverage=('gap_coverage','mean')).reset_index().to_csv(R/'oracle_summary.csv',index=False);print('ORACLE CONTROL COMPLETE',flush=True)
if __name__=='__main__':
 p=argparse.ArgumentParser();p.add_argument('--mission',type=int);p.add_argument('--audit',action='store_true');p.add_argument('--driver',action='store_true');a=p.parse_args();driver() if a.driver else mission(a.mission,a.audit)
