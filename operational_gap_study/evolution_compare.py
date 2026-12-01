"""Compare evidence accumulation on all routes, without selecting example flights."""
import json
import numpy as np,pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from settings import R
N=json.loads((R/'NAV_PLAN.json').read_text())['particles'];colors={'full':'#172b4d','empty':'#da8037','gaussian':'#178d91','neural':'#326bdd','dr':'#a3a7af'};names={'full':'Full survey','empty':'Empty, partial','gaussian':'Gaussian','neural':'Neural','dr':'Dead reckoning'};plt.rcParams.update({'font.size':11,'axes.spines.top':False,'axes.spines.right':False});fig,axs=plt.subplots(2,3,figsize=(11,7),sharex=True);rows=[];ix=np.arange(0,801,40);x=ix*.025
for col,(cid,title) in enumerate([(0,'0.8 km checkerboard'),(17,'0.4 km survey lines'),(20,'3.2 km survey lines')]):
 for method in colors:
  err=[];p=[]
  for mid in range(100):
   a=np.load(R/'traces'/f'm{mid:03d}_c{cid:02d}_{method}_n{N}.npz');err.append(a['error'][ix]);p.append(a['out'][ix,9])
  err=np.array(err);p=np.array(p);axs[0,col].plot(x,np.median(err,axis=0),c=colors[method],label=names[method]);axs[1,col].plot(x,100*np.mean(err<=100,axis=0),c=colors[method]);
  for j,k in enumerate(ix):rows.append(dict(case=cid,method=method,readings=int(k),distance_km=x[j],median_error_m=float(np.median(err[:,j])),actual_fraction_within100m=float(np.mean(err[:,j]<=100)),mean_particle_mass_within100m=float(np.mean(p[:,j]))))
 axs[0,col].set_title(title,fontweight='bold');axs[0,col].set_ylim(0,650);axs[1,col].set_ylim(0,102);axs[1,col].set_xlabel('Distance (km) · 40 readings/km')
 for ax in axs[:,col]:ax.grid(alpha=.15)
axs[0,0].set_ylabel('Median position error (m)');axs[1,0].set_ylabel('Actual routes within 100 m (%)');fig.legend(*axs[0,0].get_legend_handles_labels(),loc='lower center',ncol=5,bbox_to_anchor=(.5,-.02),fontsize=10);fig.tight_layout(rect=[0,.04,1,1]);fig.savefig(R/'figures/evolution_compare.png',dpi=160,bbox_inches='tight');fig.savefig(R/'figures/evolution_compare.pdf',bbox_inches='tight');pd.DataFrame(rows).to_csv(R/'tables/evolution_compare.csv',index=False);plt.close(fig)
