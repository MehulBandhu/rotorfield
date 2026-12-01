"""Exact weighted order statistic to avoid sorting the full particle cloud each second."""
import numpy as np,time,json
from numba import njit
from pathlib import Path
@njit(cache=True)
def weighted95(r,w):
 a=r.copy();b=w.copy();lo=0;hi=len(a)-1;target=.95
 while lo<hi:
  pivot=a[(lo+hi)//2];i=lo;j=lo;k=hi;less=0.;equal=0.
  while j<=k:
   if a[j]<pivot:
    v=a[i];a[i]=a[j];a[j]=v;v=b[i];b[i]=b[j];b[j]=v;less+=b[i];i+=1;j+=1
   elif a[j]>pivot:
    v=a[k];a[k]=a[j];a[j]=v;v=b[k];b[k]=b[j];b[j]=v;k-=1
   else:equal+=b[j];j+=1
  if target<=less:hi=i-1
  elif target<=less+equal:return pivot
  else:target-=less+equal;lo=k+1
 return a[lo]
if __name__=='__main__':
 from kernel import filt
 root=Path(__file__).parent;rng=np.random.default_rng(32)
 for n in [1,2,16,512,16384,65536]:
  for k in range(100):
   r=np.round(rng.random(n),2) if k%2 else rng.random(n);w=rng.lognormal(0,2,n);w/=w.sum();ix=np.argsort(r);expected=r[ix[min(np.searchsorted(np.cumsum(w[ix]),.95),n-1)]];assert weighted95(r,w)==expected,(n,k)
 s=(root/'kernel.py').read_text().replace('from numba import njit','from numba import njit\nfrom quantile_check import weighted95');s=s.replace('ix=np.argsort(rr);r95=rr[ix[min(np.searchsorted(np.cumsum(w[ix]),.95),N-1)]]','r95=weighted95(rr,w)');(root/'kernel_fast.py').write_text(s)
 from kernel_fast import filt as fast
 from run import inputs,config
 from prepare_maps import filename
 import pandas as pd
 d=np.load(filename('cal',0,0,6));data=inputs(pd.Series(dict(mission=1000,theta=float(d['theta']))),d['full']);cal=json.loads((root/'calibration.json').read_text());result=[]
 for method in ['full','empty','wide','safe','dr']:
  z,sigma,h,ell,mode=config(d,method,6,cal);args=[z,sigma,h,ell,data['t'],data['delta'],data['lags'],data['obs'],data['prior'],1000,16384,mode];a=filt(*args);b=fast(*args);assert np.array_equal(a,b),(method,np.max(abs(a-b)))
  start=time.monotonic();a=filt(*args);slowtime=time.monotonic()-start;start=time.monotonic();b=fast(*args);fasttime=time.monotonic()-start;result.append(dict(method=method,original_seconds=slowtime,optimized_seconds=fasttime,exact=True));print(result[-1],flush=True)
 (root/'validation/quantile_equivalence.json').write_text(json.dumps(dict(random_quantile_trials=600,full_801_epoch_flights=result),indent=2))
