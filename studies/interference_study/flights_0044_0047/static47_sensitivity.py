"""Source47-only static-ellipsoid block sensitivity; fixed final field gain convention."""
from pathlib import Path
import ast,json
import numpy as np
import pandas as pd
from scipy import signal
from scipy.optimize import least_squares
ROOT=Path(__file__).resolve().parent;O=ROOT/'results';FS=20.
def take(path,names):
 tree=ast.parse(path.read_text());exec(compile(ast.Module(body=[x for x in tree.body if isinstance(x,ast.FunctionDef) and x.name in names],type_ignores=[]),str(path),'exec'),globals())
take(ROOT.parent/'calibration_0038/analyze.py',['sphere','transform'])
take(ROOT.parent/'calibration_0038/revised_calibration.py',['solve'])
def rawgrid(n):
 d=pd.read_csv(O/f'flight_{n}_native.csv');z=d[d[['bx_ut','by_ut','bz_ut','discharge_a']].notna().all(axis=1)]
 fine=np.arange(np.ceil(z.t.iloc[0]*40),np.floor(z.t.iloc[-1]*40))/40
 v=np.column_stack([np.interp(fine,z.t,z[c]) for c in ['bx_ut','by_ut','bz_ut']]);v=signal.sosfiltfilt(signal.butter(6,8,fs=40,output='sos'),v,axis=0)[::2]
 return fine[::2],v
info=json.loads((O/'flight47_calibration_assessment.json').read_text());t,v=rawgrid(47);train=np.zeros(len(t),bool)
for a,b in info['fit_runs_s']:train|=(t>=a-1e-8)&(t<b-1e-8)
assert abs(train.sum()/20-info['unique_fit_s'])<1e-6
rng=np.random.default_rng(47034445);draws=[];statuses=[]
for seconds in [6,12]:
 length=int(seconds*20);ids=np.flatnonzero(train);starts=np.array([i for i in ids if i+length<=len(t) and train[i:i+length].all()])
 for k in range(60):
  ix=np.concatenate([np.arange(i,i+length) for i in rng.choice(starts,int(np.ceil(len(ids)/length)),replace=True)])[:len(ids)]
  try:
   p,status=solve(v[ix]);statuses.append(dict(block_s=seconds,draw=k,**status))
   if status['accepted']:draws.append((seconds,p))
  except Exception as e:statuses.append(dict(block_s=seconds,draw=k,accepted=False,error=str(e)))
np.savez_compressed(O/'ellipsoid47_bootstrap.npz',block_seconds=np.array([x[0] for x in draws]),parameters=np.array([x[1] for x in draws]))
pd.DataFrame(statuses).to_csv(O/'ellipsoid47_bootstrap_status.csv',index=False)
rows=[];windows=pd.read_csv(O/'high_lower_motion_windows.csv');windows=windows[windows.method=='ellipsoid47']
for n in [44,45,47]:
 t,v=rawgrid(n)
 for r in windows[windows.flight==n].itertuples():
  mask=(t>=r.start_s)&(t<r.end_s);vv=v[mask]
  estimates=np.array([np.linalg.norm((vv-p[:3])@transform(p).T,axis=1).mean()*1000 for _,p in draws])
  intervals=[np.percentile(estimates[np.array([x[0] for x in draws])==b],[2.5,97.5]) for b in [6,12]]
  rows.append(dict(flight=n,start_s=r.start_s,end_s=r.end_s,mean_nt=r.mean_nt,
    conditional_low_nt=float(min(x[0] for x in intervals)),conditional_high_nt=float(max(x[1] for x in intervals))))
pd.DataFrame(rows).to_csv(O/'ellipsoid47_window_sensitivity.csv',index=False)
print('Accepted',len(draws),'of',len(statuses));print(pd.DataFrame(rows).round(1).to_string(index=False))
