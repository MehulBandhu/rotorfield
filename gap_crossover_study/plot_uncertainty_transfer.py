import numpy as np,pandas as pd,json
from analyze import R,plt,save,COL
D=pd.read_csv(R/'uncertainty_transfer_summary.csv');Q=pd.read_csv(R/'uncertainty_correlation_check.csv');cal=json.loads((R/'calibration.json').read_text());fig,axs=plt.subplots(1,2,figsize=(11,4.3));d=D[D.region.eq('test')&D.method.eq('wide')&D['case'].lt(7)].sort_values('case');x=np.array([.8,1.6,2.4,3.2,4.8,6.4,8]);axs[0].plot(x,d.median_field_rmse_nT,'o-',c=COL['wide'],label='Actual hidden-field RMSE');axs[0].plot(x,d.median_sigma_nT,'o--',c='grey',label='Median model sigma');axs[0].set(xlabel='Checkerboard side (km)',ylabel='Field error scale (nT)');axs[0].legend(frameon=False,fontsize=10.5)
for region,label,color in [('cal','Calibration residuals','#658795'),('test','Held-out test residuals',COL['wide'])]:
 g=Q[Q['case'].eq(6)&Q.method.eq('wide')&Q.region.eq(region)].sort_values('distance_km');axs[1].plot(g.distance_km,g.standardized_residual_corr,'o-',c=color,label=label)
ell=cal['wide_6']['matern_length_km'];xx=np.linspace(0,3.2,200);axs[1].plot(xx,(1+np.sqrt(3)*xx/ell)*np.exp(-np.sqrt(3)*xx/ell),'--',c='black',label='Filter correlation model');axs[1].set(xlabel='Spatial separation (km)',ylabel='Standardized error correlation',ylim=(-.15,1.05));axs[1].legend(frameon=False,fontsize=10.5)
for ax in axs:ax.grid(alpha=.15)
save(fig,'uncertainty_transfer');print('Uncertainty transfer plot complete')
