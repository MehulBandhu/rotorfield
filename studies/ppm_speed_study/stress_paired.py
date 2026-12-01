"""Paired Lite-versus-1 Hz comparisons for the aiding/dropout factors."""
from pathlib import Path
import numpy as np
import pandas as pd
R=Path(__file__).resolve().parent/'stress'
cols=['trial','route','scenario','case','speed','score','error_m'];frames=[]
for folder in ['tracking','tracking_set2_dropout']:
    for f in (R/folder).glob('trial_*.csv'):
        p=pd.read_csv(f,usecols=cols);frames.append(p[(p.score=='mission_end')&p.case.isin(['Lite buffer','Toroid 1 Hz buffer'])])
d=pd.concat(frames);rows=[]
for (sc,v),q in d[d.scenario.isin(['nominal','drop30','set2','set2_drop30'])].groupby(['scenario','speed']):
    p=q.pivot(index=['route','trial'],columns='case',values='error_m');assert len(p)==100
    groups=[g[['Lite buffer','Toroid 1 Hz buffer']].to_numpy() for _,g in p.groupby(level='route')]
    a=np.full((12,9,2),np.nan)
    for i,g in enumerate(groups):a[i,:len(g)]=g
    ix=np.random.default_rng(20261127).integers(0,12,(2000,12));draw=a[ix]
    med=np.nanmedian(draw[:,:,:,0],axis=(1,2))-np.nanmedian(draw[:,:,:,1],axis=(1,2))
    tail=np.nanquantile(draw[:,:,:,0],.95,axis=(1,2))-np.nanquantile(draw[:,:,:,1],.95,axis=(1,2))
    lo,hi=np.quantile(med,[.025,.975]);tl,th=np.quantile(tail,[.025,.975])
    rows.append(dict(scenario=sc,speed=v,n=100,median_lite_minus_toroid_m=p['Lite buffer'].median()-p['Toroid 1 Hz buffer'].median(),
        median_ci_low=lo,median_ci_high=hi,p95_lite_minus_toroid_m=p['Lite buffer'].quantile(.95)-p['Toroid 1 Hz buffer'].quantile(.95),p95_ci_low=tl,p95_ci_high=th))
pd.DataFrame(rows).to_csv(R/'results/paired_lite_toroid.csv',index=False)
print(pd.DataFrame(rows).query("speed==60 and scenario=='set2_drop30'").round(2).to_string(index=False))
