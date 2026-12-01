"""Numerical-resolution check; does not tune acceptance thresholds."""
import study as s
import numpy as np
import pandas as pd

with np.load(s.ROOT/'results/prepared.npz') as a:data={k:a[k] for k in a.files}
rows=[]
for rid in range(6):
    rng=np.random.default_rng([8100,rid]);cx,cy=rng.uniform(-.5,.5,2)
    sx,sy=data['paths'][rid][1:]
    cxp,cyp=np.meshgrid(np.linspace(sx.min()-2,sx.max()+2,80),np.linspace(sy.min()-2,sy.max()+2,80))
    scale=float(np.sqrt(np.mean(s.lookup(data['fmap'],cxp.ravel(),cyp.ravel())**2)))
    for ci in [0,6]:
        case=s.CASES[ci];t,d,x,y,z,vm,pm=s.readings(data,rid,0,25.,case)
        F,Q,P=s.matrices(case[1],25.,44.43546491671945*.4473538267827184*scale)
        for cell in [.05,.025,.0125]:
            xx,yy=np.meshgrid(np.arange(-2.,2.00001,cell)+cx,np.arange(-2.,2.00001,cell)+cy)
            a,_=s.acquire(data['z'],z,x,y,F,Q,P,case[4],xx.ravel(),yy.ravel(),s.CHECKS,d,cell)
            r=a[-1]
            rows.append(dict(route=rid,case=case[0],cell_m=cell*1000,error_m=r[1]*1000,area95_km2=r[2],covered=r[6]))
    print(f'Grid resolution check {rid+1}/6 routes complete',flush=True)
pd.DataFrame(rows).to_csv(s.ROOT/'results/grid_sensitivity.csv',index=False)
