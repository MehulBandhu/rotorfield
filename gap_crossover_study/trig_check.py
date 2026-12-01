"""Reuse unchanged particle trigonometry between propagation and measurement."""
from pathlib import Path
import numpy as np,pandas as pd,json,time
from run import config,inputs
from prepare_maps import filename
R=Path(__file__).parent;s=(R/'kernel_fast.py').read_text().replace('pred=np.empty(N);ss=', 'cx=np.empty(N);sy=np.empty(N);qs=np.empty(N);pred=np.empty(N);ss=');s=s.replace('q=max(.5,1+sc[j]);x[j]+=','q=max(.5,1+sc[j]);cx[j]=c;sy[j]=s;qs[j]=q;x[j]+=');s=s.replace('c=np.cos(b[j]+bg[j]);s=np.sin(b[j]+bg[j]);q=max(.5,1+sc[j]);p=0.','c=cx[j];s=sy[j];q=qs[j];p=0.');(R/'kernel_faster.py').write_text(s)
from kernel_fast import filt
from kernel_faster import filt as faster
d=np.load(filename('cal',1,0,4));data=inputs(pd.Series(dict(mission=1001,theta=float(d['theta']))),d['full']);cal=json.loads((R/'calibration.json').read_text());records=[]
for name in ['wide','empty','full']:
 z,sigma,h,ell,mode=config(d,name,4,cal);args=(z,sigma,h,ell,data['t'],data['delta'],data['lags'],data['obs'],data['prior'],1001,16384,mode);a=filt(*args);b=faster(*args);assert np.array_equal(a,b),(name,np.max(abs(a-b)));start=time.monotonic();filt(*args);t1=time.monotonic()-start;start=time.monotonic();faster(*args);t2=time.monotonic()-start;records.append(dict(method=name,original_seconds=t1,optimized_seconds=t2,exact=True));print(records[-1],flush=True)
(R/'validation/trig_equivalence.json').write_text(json.dumps(records,indent=2))
