"""Secondary Gaussian and linear-fill navigation, same frozen inputs and particles."""
import argparse,json,time
import numpy as np,pandas as pd
from design import R,CASES
from prepare_maps import filename
from run import inputs,metrics
from kernel_fast import filt

def mission(mid,audit=False):
 N=65536 if audit else 16384;dest=R/('reference_audit' if audit else 'reference_results');dest.mkdir(exist_ok=True);outcsv=dest/f'm{mid:03d}_n{N}.csv'
 if outcsv.exists():return
 row=pd.read_csv(R/'missions.csv').set_index('mission').loc[mid];row['mission']=mid;z=np.load(filename('test',mid,0,0));data=inputs(row,z['full']);cal=json.loads((R/'calibration.json').read_text());records=[];start=time.monotonic()
 for case in CASES:
  cid=case['id'];d=np.load(filename('test',mid,0,cid));xy=data['truth'];ij=np.clip(np.floor(xy/.2+.5).astype(int),0,127);h=d['hidden'][ij[:,1],ij[:,0]];dep=d['depth'][ij[:,1],ij[:,0]];gap=np.zeros(801)
  for k in range(1,801):gap[k]=gap[k-1]+.025 if h[k] else 0
  for method,name in [('gaussian','gaussian'),('linear','empty')]:
   c=cal[f'{name}_{cid}'];idx=np.clip(np.searchsorted(c['bins'],d['depth'],side='left')-1,0,len(c['relative_rms'])-1);sigma=np.where(d['hidden'],np.array(c['relative_rms'])[idx]*float(d['amplitude']),0);out=filt(d[name],sigma,np.zeros((128,128),bool),c['matern_length_km'],data['t'],data['delta'],data['lags'],data['obs'],data['prior'],930000+mid,N,1);err=np.linalg.norm(out[:,:2]-xy,axis=1)*1000;m=metrics(err,out,h,dep);m.update(mission=mid,site=int(row.site),geometry=case['geometry'],side_km=case['side_km'],case=cid,method=method,particles=N,max_gap_run_km=float(gap.max()));records.append(m)
   if not audit or mid in [0,50]:np.savez_compressed(R/'traces'/f'm{mid:03d}_c{cid:02d}_{method}_n{N}.npz',error=err.astype(np.float32),out=out.astype(np.float32),gap=gap.astype(np.float32),hidden=h,depth=dep.astype(np.float32))
 pd.DataFrame(records).to_csv(outcsv,index=False);print('reference',mid,N,round(time.monotonic()-start,1),flush=True)
if __name__=='__main__':
 p=argparse.ArgumentParser();p.add_argument('--mission',type=int,required=True);p.add_argument('--audit',action='store_true');a=p.parse_args();mission(a.mission,a.audit)
