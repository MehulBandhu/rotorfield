"""Show the entire survey split and all physical held-out routes."""
import numpy as np,pandas as pd,json
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.patches import Rectangle,Patch
plt.rcParams.update({'font.size':12})
from design import R,split,source
raw=split.load();nav=np.load(R/'data/navigation_windows.npz');train=np.load(R/'data/train.npz')['region_train'];z=raw['z'];x=raw['x'];y=raw['y'];fig,axs=plt.subplots(1,2,figsize=(11,5));extent=[x[0]-.1,x[-1]+.1,y[0]-.1,y[-1]+.1];lo,hi=np.nanquantile(z,[.02,.98]);im=axs[0].imshow(z,origin='lower',extent=extent,cmap='RdBu_r',vmin=lo,vmax=hi);fig.colorbar(im,ax=axs[0],fraction=.04,label='Field anomaly (nT)')
reg=np.full(z.shape,np.nan);reg[train]=1;reg[raw['region']==split.VAL]=2;reg[nav['cal_region']]=3;reg[nav['test_region']]=4;from matplotlib.colors import ListedColormap
axs[1].imshow(reg,origin='lower',extent=extent,vmin=.5,vmax=4.5,cmap=ListedColormap(['#3078a0','#db9827','#4b9850','#8455a5']))
for i,j in nav['test_corners']:
 axs[1].add_patch(Rectangle((x[j]-.1,y[i]-.1),25.6,25.6,fill=False,ec='white',lw=.5,alpha=.6))
for i,j in nav['cal_corners']:axs[1].add_patch(Rectangle((x[j]-.1,y[i]-.1),25.6,25.6,fill=False,ec='black',lw=.8))
missions=pd.read_csv(R/'missions.csv')
for row in missions.itertuples():
 iy,ix=nav['test_corners'][row.site];u=np.array([np.cos(row.theta),np.sin(row.theta)]);xy=np.array([x[ix]+12.8,y[iy]+12.8])+np.array([-10,10])[:,None]*u
 axs[0].plot(xy[:,0],xy[:,1],color='black',lw=.35,alpha=.25);axs[1].plot(xy[:,0],xy[:,1],color='white',lw=.35,alpha=.4)
for ax in axs:ax.set(xlabel='Survey local easting (km)',ylabel='Survey local northing (km)');ax.set_aspect('equal')
axs[0].set_title('GSI Block 8 and all 100 test paths');axs[1].set_title('Training, calibration and final testing');axs[1].legend(handles=[Patch(color=c,label=l) for c,l in zip(['#3078a0','#db9827','#4b9850','#8455a5'],['Wide training','Checkpoint validation','Discrepancy calibration','Final navigation test'])],loc='lower left',fontsize=10,framealpha=.9)
fig.tight_layout();fig.savefig(R/'figures/geography.png',dpi=180);fig.savefig(R/'figures/geography.pdf');g=np.load(source('data/gsi200.npz'));(R/'data_provenance.json').write_text(json.dumps(dict(grid='GSI Block 8 native 37.5 m GeoTIFF anti-aliased onto 200 m local grid',origin_lon=float(g['lon0']),origin_lat=float(g['lat0']),mean_removed_nT=float(g['mean_removed']),frame='transverse Mercator about block centre, km',nominal_survey_AGL_m=80,prior_region_selection='Legacy NE test corner was chosen after comparing field statistics, before predictor training; inherited here, not a random representative global sample.',source_script='/Users/mehulbandhu/Projects/orca-magnav-drive/mappredict/scripts/p01_grid.py',split_decisions='/Users/mehulbandhu/Projects/orca-magnav-drive/mappredict/DECISIONS.md'),indent=2));print('Survey geography figure complete')
