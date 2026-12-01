"""Replay measured magnetic/aiding logs; optional truth is evaluation-only.

magnetic.csv: available_s, record_start_s, record_end_s, field_nt, valid
             optional sigma_nt (positive per-reading uncertainty).
aiding.csv: time_s, relative_e_m, relative_n_m (GNSS-free aided displacement).
prior.json: easting_m, northing_m, half_width_m OR sigma_m.
truth.csv (optional): time_s, easting_m, northing_m; never passed to navigate.
All clocks must share the same monotonic time origin. Map is the existing GSI grid.
field_nt must use the same anomaly/background-field reference as the map. Raw
total-intensity PPM readings need preprocessing; this adapter does not supply
an Earth-field model, diurnal correction or platform compensation.
"""
from pathlib import Path
import argparse,json
import numpy as np
import pandas as pd
import stress as q
import continuous_study as c
from continuous_kernel import navigate
OX,OY=607200.,1520325.

def causal_aiding(a,query,available):
 t=a.time_s.to_numpy();known=np.searchsorted(t,available,side='right')-1
 if np.any(known<0):raise ValueError('Aiding must start before every measurement availability time')
 old=np.maximum(known-1,0);out=[]
 for name in ['relative_e_m','relative_n_m']:
  v=a[name].to_numpy()/1000.;ans=np.interp(query,t,v);late=query>t[known];rate=(v[known]-v[old])/np.maximum(t[known]-t[old],1e-9);ans[late]=v[known[late]]+(query[late]-t[known[late]])*rate[late];out.append(ans)
 return np.column_stack(out)

def replay(magnetic,aiding,prior,case=0,N=65536,truth=None,data=None):
 m=magnetic.copy();a=aiding.copy()
 for frame,required in [(m,['available_s','record_start_s','record_end_s','field_nt','valid']),(a,['time_s','relative_e_m','relative_n_m'])]:
  missing=set(required)-set(frame.columns)
  if missing:raise ValueError(f'Missing columns: {sorted(missing)}')
  if not np.isfinite(frame[[x for x in required if x!='valid']]).all().all():raise ValueError('Log contains nonfinite values')
 if not m.available_s.is_monotonic_increasing or not a.time_s.is_monotonic_increasing or a.time_s.duplicated().any():raise ValueError('Log timestamps must be ordered; aiding timestamps unique')
 if not ((m.record_start_s<=m.record_end_s)&(m.record_end_s<=m.available_s)).all():raise ValueError('Recording must finish before availability')
 if not m.valid.isin([0,1,False,True]).all():raise ValueError('valid must be 0/1 or boolean')
 if ('half_width_m' in prior)==('sigma_m' in prior):raise ValueError('Specify exactly one prior width type')
 width=prior.get('half_width_m',prior.get('sigma_m'))
 if width<=0:raise ValueError('Prior width must be positive')
 center=np.array([(prior['easting_m']-OX)/1000,(prior['northing_m']-OY)/1000,width/1000 if 'half_width_m' in prior else -width/1000])
 # An explicit initial event propagates the starting prior before the first available reading.
 t0=float(a.time_s.iloc[0]);mid=(m.record_start_s.to_numpy()+m.record_end_s.to_numpy())/2;avail=m.available_s.to_numpy()
 now=causal_aiding(a,avail,avail);atmid=causal_aiding(a,mid,avail);start=causal_aiding(a,m.record_start_s.to_numpy(),avail);end=causal_aiding(a,m.record_end_s.to_numpy(),avail)
 initial=causal_aiding(a,np.array([t0]),np.array([t0]));now=np.vstack([initial,now]);delta=np.vstack([np.zeros(2),np.diff(now,axis=0)]);lag=np.vstack([np.zeros(2),now[1:]-atmid]);span=np.vstack([np.zeros(2),end-start]);times=np.r_[t0,avail]
 sigma=m.sigma_nt.to_numpy() if 'sigma_nt' in m else np.full(len(m),q.CASES[case][4])
 if not np.isfinite(sigma).all() or np.any(sigma<=0):raise ValueError('Reading uncertainties must be finite and positive')
 d=q.load_data() if data is None else data;params=c.PARAM.copy();raw=navigate(d['z'],d['fmap'],times,delta,lag,span,np.r_[0,m.field_nt.to_numpy()],np.r_[False,m.valid.to_numpy(dtype=bool)],np.r_[sigma[0],sigma],center,params,20261128,N)
 f=pd.DataFrame(raw,columns=c.COL);f['easting_m']=f.x_km*1000+OX;f['northing_m']=f.y_km*1000+OY
 if truth is not None:
  if truth.time_s.min()>times.min() or truth.time_s.max()<times.max():raise ValueError('Truth must cover the full replay')
  tx=np.interp(times,truth.time_s,truth.easting_m);ty=np.interp(times,truth.time_s,truth.northing_m);f['error_m']=np.hypot(f.easting_m-tx,f.northing_m-ty);f['covered95']=f.error_m<=f.r95_km*1000
 return f

if __name__=='__main__':
 p=argparse.ArgumentParser(description=__doc__);p.add_argument('magnetic');p.add_argument('aiding');p.add_argument('prior');p.add_argument('output');p.add_argument('--truth');p.add_argument('--case',type=int,choices=range(4),default=0);p.add_argument('--particles',type=int,default=65536);args=p.parse_args()
 out=Path(args.output)
 if out.exists():raise FileExistsError('Choose a new output path; existing replay is preserved')
 f=replay(pd.read_csv(args.magnetic),pd.read_csv(args.aiding),json.loads(Path(args.prior).read_text()),args.case,args.particles,pd.read_csv(args.truth) if args.truth else None);f.to_csv(out,index=False);print(f'Wrote {len(f)} available-time states to {out}')
