"""Post-test diagnostic only: never refits the navigation covariance."""
import json
import numpy as np,pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from settings import R,CASES
from prepare import filename
from calibrate import predict_sigma
cal=json.loads((R/'calibration.json').read_text());rows=[]
for mid in [0,1,2,3,20,21,22,23,48,49,50,51,76,77,78,79]:
 for case in CASES:
  d=np.load(filename('test',mid,0,case['id']));h=d['hidden']
  for method in ['linear','gaussian','neural']:
   c=cal[method];sig=predict_sigma(d,c,case['geometry']);u=np.divide(d[method]-d['truth200'],sig,out=np.zeros_like(sig),where=sig>0)
   for step in [1,2,4,8,16]:
    values=[]
    for dy,dx in [(0,step),(step,0)]:
     mask=h[dy:,dx:]&h[:128-dy,:128-dx];a=u[dy:,dx:][mask];b=u[:128-dy,:128-dx][mask];den=np.sqrt((a@a)*(b@b))
     if den>0:values.append(float(a@b/den))
    if values:rows.append(dict(mission=mid,site=mid%4,case=case['id'],geometry=case['geometry'],method=method,lag_km=step*.2,uncentered_correlation=float(np.mean(values))))
a=pd.DataFrame(rows);a.to_csv(R/'tables/test_error_correlation.csv',index=False);g=a.groupby(['method','site','lag_km']).uncentered_correlation.mean().groupby(['method','lag_km']).mean().reset_index();g.to_csv(R/'tables/test_error_correlation_summary.csv',index=False)
plt.rcParams.update({'font.size':11,'axes.spines.top':False,'axes.spines.right':False});fig,ax=plt.subplots(figsize=(8,4));col={'linear':'#9968b2','gaussian':'#178d91','neural':'#326bdd'}
for method in col:
 v=g[g.method==method];c=cal[method];lag=v.lag_km.to_numpy();model=c['mix']*np.exp(-lag/c['lengths_km'][1])+(1-c['mix'])*np.exp(-lag/c['lengths_km'][2]);ax.plot(lag,v.uncentered_correlation,'o-',c=col[method],label=method.title()+' test residual');ax.plot(lag,model,'--',c=col[method],alpha=.7)
ax.set(xlabel='Separation (km)',ylabel='Standardized residual correlation',ylim=(-.15,1),title='Solid: reserved-test diagnostic · dashed: frozen filter model');ax.axhline(0,c='gray',lw=.5);ax.grid(alpha=.15);ax.legend(fontsize=9);fig.tight_layout();fig.savefig(R/'figures/test_error_correlation.png',dpi=160);fig.savefig(R/'figures/test_error_correlation.pdf');plt.close(fig);print(g.to_string(index=False))
