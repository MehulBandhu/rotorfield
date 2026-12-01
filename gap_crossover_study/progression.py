"""Many-point within-gap sensitivity, aligned to each actual entry, not final recovery."""
from pathlib import Path
import numpy as np,pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from analyze import R,COL,NAMES,save
rows=[]
for cid,geo in [(13,'square'),(16,'corridor')]:
 for mid in range(100):
  for method in ['full','empty','empty_skip','small','wide','safe','gaussian','linear','dr']:
   d=np.load(R/'traces'/f'm{mid:03d}_c{cid:02d}_{method}_n16384.npz');h=d['hidden'];entry=int(np.where(h)[0][0]);dist=(np.arange(801)-entry)*.025
   for lo in np.arange(0,8,.25):
    k=h&(dist>=lo)&(dist<lo+.25)
    if k.any():rows.append(dict(mission=mid,geometry=geo,method=method,gap_distance_km=lo+.125,n_epochs=int(k.sum()),median_error_m=float(np.median(d['error'][k]))))
df=pd.DataFrame(rows);df.to_csv(R/'within_gap_progression.csv',index=False);summary=df.groupby(['geometry','method','gap_distance_km']).agg(n=('mission','size'),median_error_m=('median_error_m','median'),p10=('median_error_m',lambda x:x.quantile(.1)),p90=('median_error_m',lambda x:x.quantile(.9))).reset_index();summary.to_csv(R/'within_gap_summary.csv',index=False)
fig,axs=plt.subplots(2,2,figsize=(11,6.5),gridspec_kw={'height_ratios':[4,1]},sharex='col')
for j,geo in enumerate(['square','corridor']):
 for method in ['full','empty','wide','safe','gaussian','linear']:
  g=summary[summary.geometry.eq(geo)&summary.method.eq(method)];x=g.gap_distance_km.values;axs[0,j].plot(x,g.median_error_m,c=COL[method],label=NAMES[method]);axs[1,j].plot(x,g.n,c=COL[method])
  if method in ['empty','wide']:axs[0,j].fill_between(x,g.p10.values,g.p90.values,color=COL[method],alpha=.1)
 axs[0,j].set(title='8 km '+geo,ylabel='Median per-mission error (m)');axs[1,j].set(xlabel='Actual distance since gap entry (km)',ylabel='Missions',ylim=(0,105));top=axs[0,j].secondary_xaxis('top',functions=(lambda x:x*40,lambda x:x/40));top.set_xlabel('1 Hz readings since entry')
 for ax in axs[:,j]:ax.grid(alpha=.15)
axs[0,0].legend(frameon=False,fontsize=10.5,ncol=2);save(fig,'within_gap_progression')
print('Wrote within-gap progression',len(df),flush=True)
