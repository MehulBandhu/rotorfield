"""Keep only the small cases needed to reproduce the previous uncertainty failure."""
import sys,json
from pathlib import Path
import numpy as np,pandas as pd
from kernel import point
from settings import R,P
# Load the old generator only while converting its immutable observations into fixtures.
sys.path.insert(0,str(P/'gap_crossover_study'));import run as old
out=R/'validation/regression_inputs';out.mkdir(exist_ok=True);cal=json.loads((P/'gap_crossover_study/calibration.json').read_text())
for geo in range(3):
 for cid in [0,6,13,16]:
  d=np.load(P/'gap_crossover_study/maps'/f'cal_{geo:03d}_00_c{cid:02d}.npz');data=old.inputs(pd.Series(dict(mission=2000+geo,theta=float(d['theta']))),d['full']);_,sigma,h,ell,mode=old.config(d,'wide',cid,cal);np.savez_compressed(out/f'g{geo}_c{cid}.npz',**data,full=d['full'],neural=d['wide'],linear=d['empty'],sigma=sigma,hidden=h,null_mean=d['known_mean'])
for mid in [0,50]:
 for cid in [3,6,13,16]:
  for method in ['full','empty','wide','oracle_mean']:
   src=P/'gap_crossover_study/traces'/f'm{mid:03d}_c{cid:02d}_{method}_n16384.npz'
   if src.exists():
    dest=P/'gap_crossover_study/diagnostic_examples';dest.mkdir(exist_ok=True);(dest/src.name).write_bytes(src.read_bytes())
print('Preserved 12 calibration fixtures and representative old diagnostic traces')
