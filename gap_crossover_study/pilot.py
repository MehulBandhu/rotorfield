"""Pre-test numerical exercise on calibration geography only."""
import json,time
import numpy as np,pandas as pd
from design import R
from run import inputs,config
from prepare_maps import filename
from kernel import filt
cal=json.loads((R/'calibration.json').read_text());d=np.load(filename('cal',0,0,6));data=inputs(pd.Series(dict(mission=1000,theta=float(d['theta']))),d['full']);rows=[]
for N in [16384,65536]:
 for method in ['full','empty','wide','safe','dr']:
  field,sigma,mask,ell,mode=config(d,method,6,cal);start=time.monotonic();out=filt(field,sigma,mask,ell,data['t'],data['delta'],data['lags'],data['obs'],data['prior'],1000,N,mode);assert np.isfinite(out).all();error=np.linalg.norm(out[:,:2]-data['truth'],axis=1)*1000;rows.append(dict(N=N,method=method,seconds=time.monotonic()-start,rms_m=float(np.sqrt(np.mean(error**2))),final_m=float(error[-1])));print(rows[-1],flush=True)
(R/'validation/pilot.json').write_text(json.dumps(rows,indent=2))
