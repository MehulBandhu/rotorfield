"""Display the predeclared exploratory oracle-mean diagnostic separately."""
import numpy as np,pandas as pd
from analyze import R,plt,COL,NAMES,save
D=pd.read_csv(R/'mission_metrics.csv');O=pd.read_csv(R/'oracle_metrics.csv');O=O[O.particles.eq(16384)];ids=[0,3,6,13,16];labels=['Checker 0.8','Checker 3.2','Checker 8','Square 8','Corridor 8'];names=['full','empty','wide','oracle_mean'];colors=[COL['full'],COL['empty'],COL['wide'],'#7952a1'];rows=[]
for cid in ids:
 for method in names:
  g=O[O['case'].eq(cid)] if method=='oracle_mean' else D[D['case'].eq(cid)&D.method.eq(method)];rows.append(dict(case=cid,method=method,n=len(g),median_gap_rms_m=g.gap_rms_m.median(),p95_gap_rms_m=g.gap_rms_m.quantile(.95),gap_coverage=g.gap_coverage.mean(),median_final_m=g.final_error_m.median()))
S=pd.DataFrame(rows);S.to_csv(R/'oracle_comparison.csv',index=False);fig,axs=plt.subplots(1,2,figsize=(11,4.5));x=np.arange(len(ids));width=.19
for j,(method,color) in enumerate(zip(names,colors)):
 g=S[S.method.eq(method)].set_index('case').loc[ids];label='Correct mean + NN uncertainty' if method=='oracle_mean' else NAMES[method];axs[0].bar(x+(j-1.5)*width,g.median_gap_rms_m,width,color=color,label=label);axs[1].plot(x,g.gap_coverage*100,'o-',c=color,label=label)
for ax in axs:ax.set_xticks(x,labels,rotation=30,ha='right');ax.grid(axis='y',alpha=.15)
axs[0].set_ylabel('Median in-gap RMS error (m)');axs[1].set_ylabel('Truth inside nominal 95% radius (%)');axs[1].axhline(95,c='grey',ls=':');axs[0].legend(frameon=False,fontsize=9.5,loc='lower left',bbox_to_anchor=(0,1.02),ncol=2);save(fig,'oracle_control');print(S.to_string(index=False))
