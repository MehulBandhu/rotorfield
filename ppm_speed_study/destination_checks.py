"""Independent numerical checks and physical input-budget diagnostics."""
import os
os.environ.setdefault('OPENBLAS_NUM_THREADS','1');os.environ.setdefault('OMP_NUM_THREADS','1')
import argparse,json
import numpy as np
import pandas as pd
import destination_sensitivity as ds
import destination_engine as e

def numerical():
 d=e.load();rows=[];jobs={'baseline':{},'map_error_zero':{'map_error':0.},'wind_error_zero':{'wind':0.},'aiding_and_map':dict(heading=.25,gyro=.25,airspeed=.25,wind=.25,height=.2,map_error=.25)}
 for mid in range(2000,2004):
  b=e.scenario(d,mid,25.,'reference')
  for job,v in jobs.items():
   ctx=ds.variant(b,{**ds.DEFAULT,**v})
   for ci in [0,2]:
    for N in [2048,4096,8192,16384]:
     r=e.fly(d,ctx,ci,N);r['job']=job;rows.append(r)
  print('Numerical check',mid,flush=True)
 pd.DataFrame(rows).to_csv(ds.R/'results/particle_checks.csv',index=False)

def budgets():
 d=e.load();rows=[]
 for mid in range(1000,1100):
  b=e.scenario(d,mid,25.,'reference');v=np.linspace(0,1,201);xy=b['A'][None,:]+v[:,None]*(b['B']-b['A'])[None,:];un=[];lev=[];grad=[];hg=[]
  for x,y in xy:
   base=e.fk.at_height(d['z'],d['z20'],d['z40'],x,y,20)
   l=e.field(d['z'],d['z20'],d['z40'],d['fmap'],x,y,20,b['wave'],b['level'],0,b['levamp'],1)-base
   u=e.field(d['z'],d['z20'],d['z40'],d['fmap'],x,y,20,b['wave'],b['level'],b['amp'],0,1)-base
   dx=(e.fk.at_height(d['z'],d['z20'],d['z40'],x+.01,y,20)-e.fk.at_height(d['z'],d['z20'],d['z40'],x-.01,y,20))/20
   dy=(e.fk.at_height(d['z'],d['z20'],d['z40'],x,y+.01,20)-e.fk.at_height(d['z'],d['z20'],d['z40'],x,y-.01,20))/20
   dh=(e.fk.at_height(d['z'],d['z20'],d['z40'],x,y,21)-e.fk.at_height(d['z'],d['z20'],d['z40'],x,y,19))/2
   un.append(u);lev.append(l);grad.append(np.hypot(dx,dy));hg.append(abs(dh))
  rows.append(dict(mission=mid,unresolved_rms_nt=float(np.sqrt(np.mean(np.array(un)**2))),levelling_rms_nt=float(np.sqrt(np.mean(np.array(lev)**2))),median_map_gradient_nt_per_m=np.median(grad),height_sensitivity_nt_per_m=np.median(hg)))
 pd.DataFrame(rows).to_csv(ds.R/'results/physical_budgets.csv',index=False);print(pd.DataFrame(rows).median().to_string(),flush=True)
if __name__=='__main__':
 p=argparse.ArgumentParser();p.add_argument('stage',choices=['numerical','budgets']);a=p.parse_args();numerical() if a.stage=='numerical' else budgets()
