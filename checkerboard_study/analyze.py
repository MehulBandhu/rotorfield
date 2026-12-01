from pathlib import Path
import json
import numpy as np,pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
R=Path(__file__).resolve().parent
LABEL={'fresh_711_best':'New seed 711','fresh_712_best':'New seed 712','original_G':'Original G','gaussian':'Gaussian reference','linear':'Linear + nearest','visible_mean':'Visible mean'}
COL={'fresh_711_best':'#007d86','fresh_712_best':'#53a69e','original_G':'#964f94','gaussian':'#327eb4','linear':'#c28e2c','visible_mean':'#888888'}

def main():
 d=pd.read_csv(R/'all_scores.csv');a=json.loads((R/'training_audit.json').read_text());plt.rcParams.update({'font.size':10,'axes.spines.top':False,'axes.spines.right':False,'figure.dpi':170})
 fig,axs=plt.subplots(1,2,figsize=(11,4))
 for ax,seed in zip(axs,[711,712]):
  log=pd.read_json(R/f'train_seed{seed}.jsonl',lines=True);ax.plot(log.step,log.train,label='Exact training set',c='#007d86');ax.plot(log.step,log.val,label='Geographic validation',c='#c28e2c');ax.axvline(a[str(seed)]['best_step'],c='grey',ls=':');ax.set(title=f'Random initialization {seed}',xlabel='Optimizer updates',ylabel='Normalized hidden-pixel MSE',yscale='log');ax.legend(frameon=False);ax.grid(alpha=.15)
 fig.tight_layout();fig.savefig(R/'figures/learning_curves.png');plt.close(fig)
 fresh=d[d.method.isin(['fresh_711_best','fresh_712_best'])];canon=fresh[fresh.variant.eq('canonical')];s=canon.groupby(['region','tile_km']).agg(median_rmse_nt=('rmse_nt','median'),mean_normalized_mse=('normalized_mse','mean'),mean_skill=('skill','mean')).reset_index();s.to_csv(R/'canonical_summary.csv',index=False)
 # Average the two initialization scores within each geographic window before averaging windows.
 seedmean=fresh.groupby(['region','variant','rep','tile_km']).agg(normalized_mse=('normalized_mse','mean'),rmse_nt=('rmse_nt','mean'),skill=('skill','mean')).reset_index();seedmean.to_csv(R/'fresh_seed_mean.csv',index=False)
 fig,axs=plt.subplots(1,2,figsize=(11,4))
 for region,color in [('train','#007d86'),('val','#c28e2c'),('test','#964f94')]:
  g=seedmean[seedmean.variant.eq('canonical')&seedmean.region.eq(region)].groupby('tile_km').mean(numeric_only=True);axs[0].plot(g.index,g.rmse_nt,'o-',label=region,c=color);axs[1].plot(g.index,g.skill,'o-',label=region,c=color)
 for ax in axs:ax.set_xlabel('Checkerboard square side (km)');ax.set_xticks([.2,.4,.8,1.6]);ax.grid(alpha=.15);ax.legend(frameon=False)
 axs[0].set_ylabel('Mean per-window RMS field error (nT)');axs[1].set_ylabel('Mean skill vs visible-mean fill');fig.tight_layout();fig.savefig(R/'figures/train_test.png');plt.close(fig)
 fig,axs=plt.subplots(1,2,figsize=(11,4),sharey=True)
 for ax,region in zip(axs,['train','test']):
  for variant,col in [('canonical','#007d86'),('complement','#c28e2c'),('shifted','#964f94')]:
   g=seedmean[seedmean.region.eq(region)&seedmean.variant.eq(variant)].groupby('tile_km').mean(numeric_only=True);ax.plot(g.index,g.skill,'o-',label=variant,c=col)
  ax.set(title=region+' geography',xlabel='Square side (km)',ylabel='Mean reconstruction skill');ax.set_xticks([.2,.4,.8,1.6]);ax.legend(frameon=False);ax.grid(alpha=.15)
 fig.tight_layout();fig.savefig(R/'figures/mask_generalization.png');plt.close(fig)
 fig,axs=plt.subplots(1,2,figsize=(11,4))
 for method in LABEL:
  g=d[d.region.eq('test')&d.variant.eq('canonical')&d.method.eq(method)].groupby('tile_km').mean(numeric_only=True)
  axs[0].plot(g.index,g.rmse_nt,'o-',label=LABEL[method],c=COL[method])
  if method not in ['original_G','visible_mean']:axs[1].plot(g.index,g.skill,'o-',label=LABEL[method],c=COL[method])
 axs[0].set(xlabel='Square side (km)',ylabel='Mean RMS field error (nT)',yscale='log');axs[0].legend(frameon=False,fontsize=7)
 axs[1].set(xlabel='Square side (km)',ylabel='Mean skill',title='Original G and mean shown in left panel/table');axs[1].legend(frameon=False,fontsize=7)
 for ax in axs:ax.set_xticks([.2,.4,.8,1.6]);ax.grid(alpha=.15)
 fig.tight_layout();fig.savefig(R/'figures/references.png');plt.close(fig)
 # A small crop makes even one-cell squares visible without changing the actual test grid.
 from experiment import mask,SIZES
 fig,axs=plt.subplots(1,4,figsize=(11,3))
 for ax,tp in zip(axs,SIZES):ax.imshow(mask(tp)[:32,:32],origin='lower',extent=[0,6.4,0,6.4],cmap='Greys',vmin=0,vmax=1);ax.set(title=f'{tp*.2:g} km squares',xlabel='Easting (km)')
 axs[0].set_ylabel('Northing (km)');fig.tight_layout();fig.savefig(R/'figures/masks.png');plt.close(fig)
 ex=np.load(R/'examples.npz');tp=4;truth=ex[f'test_{tp}_truth'];hidden=ex[f'test_{tp}_hidden'];v=np.quantile(truth,[.02,.98]);fig,axs=plt.subplots(2,3,figsize=(11,7))
 for ax,method in zip(axs[0],['truth','gaussian','fresh_711_best']):
  z=truth if method=='truth' else ex[f'test_{tp}_{method}'];ax.imshow(z,origin='lower',cmap='RdBu_r',vmin=v[0],vmax=v[1]);ax.set_title({'truth':'Full reference','gaussian':'Gaussian reference','fresh_711_best':'New network, seed 711'}[method])
 axs[1,0].imshow(np.where(hidden,np.nan,truth),origin='lower',cmap='RdBu_r',vmin=v[0],vmax=v[1]);axs[1,0].set_title('Input: hidden squares blank')
 for ax,method in zip(axs[1,1:],['gaussian','fresh_711_best']):
  im=ax.imshow(np.where(hidden,ex[f'test_{tp}_{method}']-truth,np.nan),origin='lower',cmap='RdBu_r',vmin=-100,vmax=100);ax.set_title('Fill error on hidden cells (nT)')
 for ax in axs.ravel():ax.set_xlabel('Cell column');ax.set_ylabel('Cell row')
 fig.tight_layout();fig.subplots_adjust(right=.90);fig.colorbar(im,cax=fig.add_axes([.92,.15,.015,.3]),label='Error (nT), clipped +/-100');fig.savefig(R/'figures/example.png');plt.close(fig)
 paired=[]
 for size in [.2,.4,.8,1.6]:
  for method in ['fresh_711_best','fresh_712_best','original_G','gaussian','linear']:
   for region in ['train','val','test']:
    g=d[d.region.eq(region)&d.variant.eq('canonical')&d.tile_km.eq(size)&d.method.eq(method)];paired.append(dict(size_km=size,method=method,region=region,n=len(g),mean_rmse_nt=g.rmse_nt.mean(),mean_normalized_mse=g.normalized_mse.mean(),mean_skill=g.skill.mean()))
 pd.DataFrame(paired).to_csv(R/'comparison_table.csv',index=False)
 print(s.to_string(index=False));print(pd.DataFrame(paired).query('region=="test"').to_string(index=False))
if __name__=='__main__':main()
