"""Predetermined numerical checks, separate from the 100 evaluation missions."""
import os
os.environ.setdefault('OPENBLAS_NUM_THREADS','1');os.environ.setdefault('OMP_NUM_THREADS','1')
import pandas as pd
from field_operation import load,scenario,fly,R
D=load();rows=[]
for mid in range(2000,2004):
 ctx=scenario(D,mid,25.,'reference')
 for ci in [0,2]:
  for N in [2048,4096,8192,16384]:
   r=fly(D,ctx,ci,N,'magnetic',True);rows.append(r);print(mid,ci,N,r['nav_median_m'],r['home_miss_m'],flush=True)
pd.DataFrame(rows).to_csv(R/'results/particle_checks.csv',index=False)
