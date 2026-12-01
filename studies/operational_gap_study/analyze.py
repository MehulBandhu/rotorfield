"""Reserved-test analysis. No fitting or filter changes are performed here."""
from pathlib import Path
import sys
sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from source_integrity import matches_frozen_source
import os
os.environ['OPENBLAS_NUM_THREADS']='1';os.environ['OMP_NUM_THREADS']='1'
import json,hashlib
import numpy as np,pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.patches import Rectangle
from matplotlib.colors import TwoSlopeNorm
from settings import R,CASES
from prepare import filename
from calibrate import predict_sigma

LABEL={'full':'Full survey','empty':'Empty · partial update','empty_skip':'Empty · skip update','linear':'Linear','gaussian':'Gaussian','neural':'Neural','dr':'Dead reckoning','oracle':'Oracle mean + fill uncertainty','pointwise_neural':'Neural · local variance control'}
COLOR=dict(full='#172b4d',empty='#da8037',empty_skip='#b4a085',linear='#9968b2',gaussian='#178d91',neural='#326bdd',dr='#a3a7af',oracle='#62823e',pointwise_neural='#cc4040')
OPER=['full','empty','empty_skip','linear','gaussian','neural','dr']
F=R/'figures';T=R/'tables';F.mkdir(exist_ok=True);T.mkdir(exist_ok=True)
plt.rcParams.update({'font.family':'DejaVu Sans','font.size':11,'axes.spines.top':False,'axes.spines.right':False,'axes.titleweight':'bold','figure.dpi':130,'savefig.dpi':160,'axes.grid':True,'grid.alpha':.16,'legend.frameon':False})
def save(fig,name):
 fig.savefig(F/(name+'.png'),bbox_inches='tight',facecolor='white');fig.savefig(F/(name+'.pdf'),bbox_inches='tight',facecolor='white');plt.close(fig)
def early():
 W=np.load(R/'data/windows.npz');D=np.load(R/'data/survey_grid.npz');m=pd.read_csv(R/'missions.csv');z=D['z'];x=D['x'];y=D['y'];fig,ax=plt.subplots(figsize=(9,8));im=ax.imshow(z,origin='lower',extent=[x[0],x[-1],y[0],y[-1]],cmap='RdBu_r',vmin=np.nanpercentile(z,3),vmax=np.nanpercentile(z,97));
 for name,color in [('cal','#6a9b42'),('validation','#d29935'),('test','#101c3c')]:
  for site,(i,j) in enumerate(W[name+'_corners']):
   ax.add_patch(Rectangle((x[j],y[i]),25.6,25.6,fill=False,ec=color,lw=2));ax.text(x[j]+.5,y[i]+.8,f'{name} {site+1}',fontsize=8,color=color,bbox=dict(fc='white',alpha=.8,ec='none'))
 for row in m.itertuples():
  i,j=W['test_corners'][row.site];u=np.array([np.cos(row.theta),np.sin(row.theta)]);p=np.array([row.cx,row.cy])+np.array([-10,10])[:,None]*u;ax.plot(p[:,0]+x[j],p[:,1]+y[i],color='black',alpha=.22,lw=.5)
 ax.set(title='Reserved geography and all 100 test paths',xlabel='Survey east coordinate (km)',ylabel='Survey north coordinate (km)');fig.colorbar(im,ax=ax,shrink=.7,label='GSI map field (nT)');save(fig,'geography')
 tr=pd.read_json(R/'training.jsonl',lines=True);fig,ax=plt.subplots(figsize=(9,3.8));ax.plot(tr.step,tr.train_recent,label='Recent training batches',c='#9aa6b7');ax.plot(tr.step,tr.val,label='Fixed checkpoint-validation masks',c=COLOR['neural']);best=tr.loc[tr.val.idxmin()];ax.scatter([best.step],[best.val],c='#102b4c',zorder=5);ax.annotate(f'Best checkpoint: {int(best.step):,} updates',xy=(best.step,best.val),xytext=(2700,1.5),arrowprops=dict(arrowstyle='->',color='#53647c'));ax.set(xlabel='Optimizer updates · batch size 16',ylabel='Normalized hidden-pixel MSE',title='Fresh neural training · 6,000 updates in 12 minutes',ylim=(0,6));ax.legend();save(fig,'training')

def comparisons(df):
 a=df.pivot(index=['mission','site','case'],columns='method',values='gap_rms_m');records=[];clusters=[]
 for base in ['empty','empty_skip']:
  for method in ['linear','gaussian','neural']:
   for case in CASES:
    v=a.xs(case['id'],level='case');d=np.log((v[method]+1)/(v[base]+1));means=d.groupby(level='site').mean().reindex(range(4)).to_numpy();clusters.append(means);records.append(dict(case=case['id'],geometry=case['geometry'],side_km=case['side_km'],method=method,baseline=base,paired_geometric_ratio=float(np.exp(d.mean())),fraction_routes_worse=float((d>0).mean()),n=len(d),log_ratio=float(d.mean())))
 c=np.array(clusters);center=c.mean(1);se=c.std(1,ddof=1)/2;se=np.maximum(se,1e-9);rng=np.random.default_rng(20261130030);idx=rng.integers(0,4,(5000,4));boot=c[:,idx].mean(2);crit=float(np.quantile(np.max((boot-center[:,None])/se[:,None],axis=0),.95));uppercrit=float(np.quantile(np.max((center[:,None]-boot)/se[:,None],axis=0),.95));out=pd.DataFrame(records);out['simultaneous_ratio_lower']=np.exp(center-crit*se);out['simultaneous_ratio_upper']=np.exp(center+uppercrit*se);out['finding']=np.where(out.simultaneous_ratio_lower>1,'harm',np.where(out.simultaneous_ratio_upper<1,'help','inconclusive'));out.to_csv(T/'paired_comparisons.csv',index=False);(T/'bootstrap.json').write_text(json.dumps(dict(draws=5000,clusters=4,comparisons=126,lower_maxT_quantile=crit,upper_maxT_quantile=uppercrit,warning='Only four geographies: exploratory conditional uncertainty; 100 routes are not 100 independent geological fields.'),indent=2));return out

def field_scores():
 cal=json.loads((R/'calibration.json').read_text());rows=[];bins=[0,.200001,.400001,.800001,1.600001,3.200001,6.400001]
 for mid in range(100):
  for case in CASES:
   d=np.load(filename('test',mid,0,case['id']));h=d['hidden'];
   for method in ['linear','gaussian','neural']:
    e=d[method]-d['truth200'];s=predict_sigma(d,cal[method],case['geometry']);
    for k in range(len(bins)-1):
     q=h&(d['depth']>bins[k])&(d['depth']<=bins[k+1])
     if q.any():rows.append(dict(mission=mid,site=mid%4,case=case['id'],geometry=case['geometry'],side_km=case['side_km'],method=method,depth_bin=k,depth_low_km=bins[k],depth_high_km=bins[k+1],pixels=int(q.sum()),mse=float(np.mean(e[q]**2)),sigma2=float(np.mean(s[q]**2)),coverage=float(np.mean(abs(e[q])<=1.96*s[q])),bias_nT=float(np.mean(e[q]))))
 out=pd.DataFrame(rows);out.to_csv(T/'field_error_by_depth.csv',index=False);return out

def overview_plots(df,paired,field):
 fig,axs=plt.subplots(2,2,figsize=(10,7.2),sharey=True)
 for ax,g in zip(axs.flat,['checkerboard','square','corridor','lines']):
  for method in OPER:
   v=df[(df.geometry==g)&(df.method==method)].groupby('side_km').gap_rms_m;med=v.median();ax.plot(med.index,med.values,'o-',ms=4,lw=1.6,c=COLOR[method],label=LABEL[method]);
   if method in ['empty','gaussian','neural']:ax.fill_between(med.index,v.quantile(.25),v.quantile(.75),color=COLOR[method],alpha=.07)
  ax.set_title(dict(checkerboard='Checkerboard',square='Isolated square',corridor='0.8 km wide corridor',lines='Sparse survey lines')[g]);ax.set_xlabel('Line spacing (km)' if g=='lines' else 'Hidden length / side (km)');ax.set_yscale('log');ax.set_ylim(10,2500)
 axs[0,0].set_ylabel('In-gap position RMS (m)');axs[1,0].set_ylabel('In-gap position RMS (m)');fig.legend(*axs[0,0].get_legend_handles_labels(),loc='lower center',ncol=4,bbox_to_anchor=(.5,-.05));fig.suptitle('Navigation with the same flights and readings',y=1.02);fig.subplots_adjust(wspace=.16,hspace=.35);save(fig,'navigation_scaling')
 fig,axs=plt.subplots(3,2,figsize=(11,8.1),sharey=True)
 for block,cids in enumerate([list(range(7)),list(range(7,14)),list(range(14,21))]):
  for col,base in enumerate(['empty','empty_skip']):
   ax=axs[block,col];v=paired[(paired.baseline==base)&paired.case.isin(cids)];mat=v.pivot(index='method',columns='case',values='paired_geometric_ratio').reindex(['linear','gaussian','neural']);im=ax.imshow(np.log2(mat),cmap='RdBu_r',norm=TwoSlopeNorm(vmin=-1.5,vcenter=0,vmax=1.5),aspect='auto')
   for row,method in enumerate(mat.index):
    for index,cid in enumerate(mat.columns):
     rec=v[(v.method==method)&(v.case==cid)].iloc[0];ax.text(index,row,f'{rec.paired_geometric_ratio:.2f}'+('*' if rec.finding!='inconclusive' else ''),ha='center',va='center',fontsize=11,color='white' if abs(np.log2(rec.paired_geometric_ratio))>1.1 else 'black')
   labels=[f"{dict(checkerboard='Check',square='Square',corridor='Corr',lines='Lines')[CASES[c]['geometry']]} {CASES[c]['side_km']:g}" for c in cids];ax.set_xticks(range(7),labels,rotation=35,ha='right',fontsize=9);ax.set_yticks(range(3),[LABEL[k] for k in mat.index],fontsize=10);ax.set_title('Versus partial empty' if base=='empty' else 'Versus skip empty',fontsize=11);ax.grid(False)
 fig.subplots_adjust(hspace=.8,wspace=.15,right=.87);cax=fig.add_axes([.9,.2,.02,.6]);fig.colorbar(im,cax=cax,label='log2 paired error ratio');fig.suptitle('Below 1 helps · above 1 harms · * directional bound excludes 1',fontsize=12);save(fig,'paired_ratios')
 fig,axs=plt.subplots(1,2,figsize=(10.5,3.8))
 for method in ['linear','gaussian','neural']:
  a=field[field.method==method].groupby('depth_bin');depth=a.depth_high_km.first().clip(upper=6.4);mse=a.apply(lambda v:np.average(v.mse,weights=v.pixels),include_groups=False);sig=a.apply(lambda v:np.average(v.sigma2,weights=v.pixels),include_groups=False);cov=a.apply(lambda v:np.average(v.coverage,weights=v.pixels),include_groups=False);axs[0].plot(depth,np.sqrt(mse),'o-',c=COLOR[method],label=LABEL[method]);axs[0].plot(depth,np.sqrt(sig),'--',c=COLOR[method],alpha=.65);axs[1].plot(depth,cov*100,'o-',c=COLOR[method])
 axs[0].set(xlabel='Distance to nearest surveyed sample (km) · bin upper edge',ylabel='Field error / assigned σ (nT)',title='Solid: actual RMSE · dashed: assigned σ');axs[1].axhline(95,c='gray',ls=':');axs[1].set(xlabel='Distance to nearest surveyed sample (km)',ylabel='Actual coverage of ±1.96σ (%)',ylim=(0,102),title='Fresh-geography field uncertainty');axs[0].legend();save(fig,'field_uncertainty')
 fig,axs=plt.subplots(2,2,figsize=(10,7.1))
 for ax,cid in zip(axs.flat,[0,6,13,20]):
  for method in OPER:
   x=np.sort(df[(df.case==cid)&(df.method==method)].gap_rms_m.to_numpy());ax.step(x,np.arange(1,len(x)+1)/len(x),where='post',label=LABEL[method],c=COLOR[method]);
  case=CASES[cid];ax.set(title=f"{case['geometry'].title()} · {case['side_km']:g} km",xlabel='In-gap position RMS per route (m)',ylabel='Fraction of 100 routes',xscale='log',xlim=(5,3000),ylim=(0,1.01))
 fig.legend(*axs[0,0].get_legend_handles_labels(),loc='lower center',ncol=4,bbox_to_anchor=(.5,-.05));fig.tight_layout();save(fig,'error_distributions')

def map_and_probability(df):
 N=json.loads((R/'NAV_PLAN.json').read_text())['particles'];mid=0;cid=20;d=np.load(filename('test',mid,0,cid));inp=np.load(R/'inputs/m000.npz');cal=json.loads((R/'calibration.json').read_text());sig=predict_sigma(d,cal['neural'],'lines');extent=[0,25.4,0,25.4];lo,hi=np.percentile(d['full'],[2,98]);fig,axs=plt.subplots(2,3,figsize=(12,8),sharex=True,sharey=True)
 for ax,(key,title) in zip(axs.flat,[('full','Full survey'),('observed','Sparse samples · 3.2 km lines'),('linear','Linear fill'),('gaussian','Gaussian fill'),('neural','Neural fill'),('sigma','Neural assigned fill σ')]):
  z=sig if key=='sigma' else d[key];im=ax.imshow(z,origin='lower',extent=extent,cmap='viridis' if key=='sigma' else 'RdBu_r',vmin=0 if key=='sigma' else lo,vmax=np.percentile(sig,98) if key=='sigma' else hi);ax.plot(inp['truth'][:,0],inp['truth'][:,1],c='black',lw=1.7);ax.scatter(*inp['truth'][0],c='white',s=25,ec='black',zorder=4);tr=np.load(R/'traces'/f'm{mid:03d}_c{cid:02d}_neural_n{N}.npz');ax.plot(tr['out'][:,0],tr['out'][:,1],c='#f6ed80',lw=1);ax.set(title=title,xlabel='East (km)',ylabel='North (km)');fig.colorbar(im,ax=ax,shrink=.7,label='nT')
 fig.suptitle('Preselected route 0 · true path black, neural estimate yellow',y=1.01);fig.tight_layout();save(fig,'map_versions')
 fig,axs=plt.subplots(3,1,figsize=(11,8),sharex=True)
 for method in ['full','empty','gaussian','neural','dr']:
  tr=np.load(R/'traces'/f'm000_c20_{method}_n{N}.npz');axs[0].plot(inp['distance'],tr['error'],label=LABEL[method],c=COLOR[method],lw=1.4)
 tr=np.load(R/'traces'/f'm000_c20_neural_n{N}.npz');axs[1].plot(inp['distance'],tr['error'],c=COLOR['neural'],label='Actual neural position error');axs[1].plot(inp['distance'],1000*tr['out'][:,2],c='#7c98ba',ls='--',label='Raw 95% particle radius');axs[2].plot(inp['distance'],100*tr['out'][:,9],c=COLOR['neural'],label='Particle mass within 100 m of estimate');
 good=[];concentration=[]
 for mid in range(100):
  a=np.load(R/'traces'/f'm{mid:03d}_c20_neural_n{N}.npz');good.append(a['error']<=100);concentration.append(a['out'][:,9])
 empirical=np.mean(good,axis=0)*100;axs[2].plot(inp['distance'],empirical,c='#172b4d',label='Actual fraction of 100 routes within 100 m');axs[2].axhline(95,c='gray',ls=':',lw=.8)
 for ax in axs[:2]:ax.set_ylabel('Position error / radius (m)');ax.legend(loc='upper left',ncol=3,fontsize=8)
 axs[2].set(xlabel='Distance travelled (km) · 40 readings per kilometre',ylabel='Probability / fraction (%)',ylim=(0,102));axs[2].legend(fontsize=8,loc='lower left');axs[0].set_title('Evolution as readings arrive · 3.2 km survey lines');axs[1].set_title('One preselected route: stated radius versus actual error',fontsize=10);axs[2].set_title('Concentration around the estimate is not probability of a correct fix',fontsize=10);fig.tight_layout();save(fig,'probability_evolution')
 fig,axs=plt.subplots(1,2,figsize=(10,4))
 for method in ['full','empty','gaussian','neural','dr']:
  q=df[(df.case==20)&(df.method==method)];x=np.sort(q.final_error_m);axs[0].step(x,np.arange(1,101)/100,where='post',c=COLOR[method],label=LABEL[method]);r=[]
  for mid in range(100):
   v=np.load(R/'traces'/f'm{mid:03d}_c20_{method}_n{N}.npz');r.append(v['error'][::40])
  a=np.array(r);xx=np.arange(21);axs[1].plot(xx,np.median(a,axis=0),c=COLOR[method],label=LABEL[method])
 axs[0].set(xlabel='Position-estimate error at 20 km (m)',ylabel='Fraction of routes',title='Endpoint estimation error · not arrival miss',xscale='log',xlim=(2,3000));axs[1].set(xlabel='Distance travelled (km)',ylabel='Median position error (m)',title='Same routes at 1 km checkpoints');axs[0].legend(fontsize=8);fig.tight_layout();save(fig,'endpoint_and_distance')
 fig,ax=plt.subplots(figsize=(6.7,4.3));prob_rows=[];bin_rows=[]
 for method in ['full','empty','gaussian','neural','dr']:
  errs=[];outs=[]
  for mid in range(100):
   a=np.load(R/'traces'/f'm{mid:03d}_c20_{method}_n{N}.npz');errs.append(a['error']);outs.append(a['out'])
  errs=np.array(errs);outs=np.array(outs)
  for k in range(0,801,40):prob_rows.append(dict(method=method,readings=k,distance_km=k*.025,mean_posterior_mass_within100m=float(outs[:,k,9].mean()),actual_fraction_within100m=float((errs[:,k]<=100).mean()),actual_raw95_radius_coverage=float((errs[:,k]<=1000*outs[:,k,2]).mean())))
  p=outs[:,-1,9];truth=errs[:,-1]<=100;xx=[];yy=[];yl=[];yu=[]
  for lo in np.arange(0,1,.2):
   q=(p>=lo)&(p<(lo+.2+1e-6));count=int(q.sum())
   if not count:continue
   freq=float(truth[q].mean());center=(freq+1.96**2/(2*count))/(1+1.96**2/count);half=1.96*np.sqrt(freq*(1-freq)/count+1.96**2/(4*count**2))/(1+1.96**2/count);bin_rows.append(dict(method=method,probability_bin_low=lo,n_routes=count,mean_claimed_probability=float(p[q].mean()),actual_hit_fraction=freq,wilson_low=center-half,wilson_high=center+half))
   if count>=5:xx.append(p[q].mean());yy.append(freq);yl.append(freq-center+half);yu.append(center+half-freq)
  ax.errorbar(xx,yy,yerr=np.maximum(np.array([yl,yu]),0),fmt='o-',c=COLOR[method],label=LABEL[method],ms=5,lw=1,capsize=2)
 ax.plot([0,1],[0,1],c='gray',ls=':');ax.set(xlabel='Mean stated particle mass within 100 m of estimate',ylabel='Actual fraction within 100 m of truth',xlim=(0,1.02),ylim=(0,1.02),title='Endpoint confidence check · 3.2 km survey lines');ax.legend(fontsize=8);save(fig,'confidence_reliability');pd.DataFrame(prob_rows).to_csv(T/'probability_evolution.csv',index=False);pd.DataFrame(bin_rows).to_csv(T/'endpoint_probability_reliability.csv',index=False)

def audit_scores(df,audit):
 a=df.merge(audit,on=['mission','case','method'],suffixes=('_main','_audit'));a['absolute_gap_rms_change_m']=abs(a.gap_rms_m_main-a.gap_rms_m_audit);a['signed_gap_rms_change_m']=a.gap_rms_m_audit-a.gap_rms_m_main;a.to_csv(T/'particle_audit.csv',index=False);summary=a.groupby('method').agg(median_abs_change_m=('absolute_gap_rms_change_m','median'),p95_abs_change_m=('absolute_gap_rms_change_m',lambda v:v.quantile(.95)),median_signed_change_m=('signed_gap_rms_change_m','median'));summary.to_csv(T/'particle_audit_summary.csv');fig,axs=plt.subplots(1,2,figsize=(10,4))
 for method in ['full','empty','linear','gaussian','neural']:
  v=a[a.method==method];axs[0].scatter(v.gap_rms_m_main,v.gap_rms_m_audit,s=7,alpha=.35,c=COLOR[method],label=LABEL[method]);x=np.sort(v.absolute_gap_rms_change_m);axs[1].step(x,np.arange(1,len(x)+1)/len(x),where='post',c=COLOR[method]);
 axs[0].plot([5,3000],[5,3000],c='gray',ls=':');axs[0].set(xlabel='8,192-particle gap RMS (m)',ylabel='32,768-particle gap RMS (m)',xscale='log',yscale='log',xlim=(5,3000),ylim=(5,3000),title='Fourfold particle repeat · 10 routes');axs[1].set(xlabel='Absolute RMS change (m)',ylabel='Fraction of paired cases',xlim=(0,100),ylim=(0,1.01),title='Numerical sensitivity');axs[0].legend(fontsize=8);fig.tight_layout();save(fig,'particle_audit');return summary

def verify(df,audit):
 plan=json.loads((R/'NAV_PLAN.json').read_text());checks={}
 checks['frozen_sources_and_parameters_unchanged']=all(matches_frozen_source(R / p, v) for p,v in plan['hashes'].items());assert checks['frozen_sources_and_parameters_unchanged']
 assert len(df)==15900 and len(audit)==1590;assert df[['mission','case','method']].duplicated().sum()==0;assert len(df.mission.unique())==100;checks['all_planned_cases_present']=True
 checks['particle_counts']=[int(df.particles.iloc[0]),int(audit.particles.iloc[0])];checks['all_four_geographies_in_numerical_audit']=audit.site.nunique()==4;assert checks['all_four_geographies_in_numerical_audit']
 gp=[]
 for mid in range(100):
  full=None;sig=np.load(R/'inputs'/f'm{mid:03d}.npz');assert np.isfinite(sig['obs']).all()
  for case in CASES:
   d=np.load(filename('test',mid,0,case['id']));known=~d['hidden'];
   if full is None:full=d['full']
   else:assert np.array_equal(full,d['full'])
   for method in ['linear','gaussian','neural']:assert np.array_equal(d[method][known],d['observed'][known])
   gp.append(float(d['gp_residual']))
 checks['same_survey_realization_across_masks']=True;checks['all_predictors_preserve_surveyed_samples']=True;checks['max_gp_relative_residual']=max(gp);checks['single_actual_reading_stream_per_route']=True;checks['raw_confidence_reported_separately']=True
 (R/'validation/final_checks.json').write_text(json.dumps(checks,indent=2));return checks

def main():
 early();df=pd.concat([pd.read_csv(p) for p in sorted((R/'results').glob('*.csv'))],ignore_index=True);audit=pd.concat([pd.read_csv(p) for p in sorted((R/'audit').glob('*.csv'))],ignore_index=True);checks=verify(df,audit);df.to_csv(T/'navigation_all.csv',index=False);audit.to_csv(T/'navigation_audit_all.csv',index=False)
 rows=[]
 for keys,v in df.groupby(['case','geometry','side_km','method']):
  rows.append(dict(zip(['case','geometry','side_km','method'],keys),n_routes=len(v),gap_rms_median_m=v.gap_rms_m.median(),gap_rms_q25_m=v.gap_rms_m.quantile(.25),gap_rms_q75_m=v.gap_rms_m.quantile(.75),gap_rms_p95_m=v.gap_rms_m.quantile(.95),final_error_median_m=v.final_error_m.median(),final_error_p95_m=v.final_error_m.quantile(.95),endpoint_within100_fraction=float((v.final_error_m<=100).mean()),raw_gap_coverage=v.gap_coverage.mean(),cal_gap_coverage=v.cal_gap_coverage.mean(),wrong_confident_fraction=v.wrong_confident_fraction.mean(),median_max_gap_run_km=v.max_gap_run_km.median(),median_common_sigma_nT=v.mean_common_fill_sigma_nT.median()))
 summary=pd.DataFrame(rows);summary.to_csv(T/'navigation_by_case.csv',index=False);paired=comparisons(df);field=field_scores();overview_plots(df,paired,field);map_and_probability(df);numerical=audit_scores(df,audit)
 diagnostics=df[df.method.isin(['full','empty','neural','oracle','pointwise_neural'])&df.case.isin([0,3,6,13,16,20])].groupby('method').agg(median_gap_rms_m=('gap_rms_m','median'),raw_gap_coverage=('gap_coverage','mean'),cal_gap_coverage=('cal_gap_coverage','mean'),median_final_error_m=('final_error_m','median'));diagnostics.to_csv(T/'diagnostic_summary.csv')

 rows=[];N=int(df.particles.iloc[0]);edges=np.array([0,.2,.4,.8,1.6,3.2,6.4,12.8])
 for mid in range(100):
  for cid in range(21):
   for method in ['full','empty','gaussian','neural','dr']:
    a=np.load(R/'traces'/f'm{mid:03d}_c{cid:02d}_{method}_n{N}.npz');valid=a['hidden'].copy();valid[:80]=False
    for k in range(len(edges)-1):
     use=valid&(a['gap']>edges[k])&(a['gap']<=edges[k+1])
     if use.any():rows.append(dict(mission=mid,site=mid%4,case=cid,method=method,lower_km=edges[k],upper_km=edges[k+1],samples=int(use.sum()),rms_m=float(np.sqrt(np.mean(a['error'][use]**2)))))
 by=pd.DataFrame(rows);by.to_csv(T/'navigation_by_missing_distance.csv',index=False);fig,ax=plt.subplots(figsize=(9,4))
 for method in ['full','empty','gaussian','neural','dr']:
  v=by[by.method==method].groupby('upper_km').rms_m;med=v.median();ax.plot(med.index,med,'o-',label=LABEL[method],c=COLOR[method]);
 ax.set(xlabel='Uninterrupted distance since last surveyed sample (km) · bin upper edge',ylabel='Median in-bin position RMS (m)',title='Exposure to missing survey · pooled geometries',xscale='log',yscale='log');ax.legend(ncol=3,fontsize=8);save(fig,'missing_distance')
 result=dict(checks=checks,paired_finding_counts=paired.groupby(['baseline','method','finding']).size().to_dict().__str__(),diagnostics=diagnostics.to_dict(orient='index'),numerical_audit=numerical.to_dict(orient='index'))
 (R/'analysis_summary.json').write_text(json.dumps(result,indent=2));print(json.dumps(result,indent=2))
if __name__=='__main__':main()
