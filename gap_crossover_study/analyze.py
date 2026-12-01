"""Frozen paired inference; figures distinguish exposure, reconstruction, and navigation."""
import os
os.environ['OPENBLAS_NUM_THREADS']='1';os.environ['OMP_NUM_THREADS']='1'
from pathlib import Path
import json,hashlib,argparse
import numpy as np,pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from design import R,CASES
from prepare_maps import filename
NAMES={'full':'Full survey','empty':'Empty: partial','empty_skip':'Empty: skip','small':'Narrow-trained NN','wide':'Wide-trained NN','safe':'Selective fill','dr':'Dead reckoning','naive':'Wide NN: overtrusted','gaussian':'Gaussian process','linear':'Linear interpolation'}
COL={'full':'#12616d','empty':'#303744','empty_skip':'#8b95a1','small':'#b03f63','wide':'#dd8a21','safe':'#448b53','dr':'#8c5cbb','naive':'#e32636','gaussian':'#287bc2','linear':'#a27d43'}
METHODS=['full','empty','empty_skip','small','wide','safe','dr']
plt.rcParams.update({'font.size':13,'axes.spines.top':False,'axes.spines.right':False,'figure.dpi':160,'savefig.facecolor':'white','axes.titleweight':'bold'})

def save(fig,name):
 fig.tight_layout();fig.savefig(R/'figures'/f'{name}.png',dpi=180);fig.savefig(R/'figures'/f'{name}.pdf');plt.close(fig)

def field_metrics():
 records=[];depth=[]
 for mid in range(100):
  for case in CASES:
   d=np.load(filename('test',mid,0,case['id']));h=d['hidden'];truth=d['full'];base=truth-float(d['known_mean'])
   for name in ['small','wide','gaussian','empty']:
    e=d[name]-truth;assert np.array_equal(d[name][~h],truth[~h]);records.append(dict(mission=mid,case=case['id'],geometry=case['geometry'],side_km=case['side_km'],method=name,hidden_rmse_nT=float(np.sqrt(np.mean(e[h]**2))),skill=float(1-np.sum(e[h]**2)/np.sum(base[h]**2)),gp_residual=float(d['gaussian_residual'])))
    for lo,hi in zip([0,.2,.4,.8,1.2,1.6,2.4,3.2,4.8],[.2,.4,.8,1.2,1.6,2.4,3.2,4.8,25.6]):
     k=h&(d['depth']>lo)&(d['depth']<=hi+1e-7)
     if k.any():depth.append(dict(mission=mid,case=case['id'],geometry=case['geometry'],side_km=case['side_km'],method=name,lo=lo,hi=hi,rmse_nT=np.sqrt(np.mean(e[k]**2)),skill=1-np.sum(e[k]**2)/np.sum(base[k]**2),pixels=int(k.sum())))
  if mid%20==0:print('field',mid,flush=True)
 df=pd.DataFrame(records);df.to_csv(R/'reconstruction.csv',index=False);pd.DataFrame(depth).to_csv(R/'reconstruction_depth.csv',index=False);df.groupby(['geometry','side_km','method']).agg(n=('mission','size'),median_rmse_nT=('hidden_rmse_nT','median'),median_skill=('skill','median'),max_gp_residual=('gp_residual','max')).reset_index().to_csv(R/'reconstruction_summary.csv',index=False)
 fig,axs=plt.subplots(1,2,figsize=(11,4))
 for name in ['small','wide','gaussian','empty']:
  g=df[df.geometry.eq('checkerboard')&df.method.eq(name)].groupby('side_km').median(numeric_only=True);axs[0].plot(g.index,g.hidden_rmse_nT,'o-',color=COL.get('linear' if name=='empty' else name,'#297dc1'),label=('Linear interpolation' if name=='empty' else NAMES.get(name,'Gaussian process')));axs[1].plot(g.index,g.skill,'o-',color=COL.get('linear' if name=='empty' else name,'#297dc1'))
 axs[0].set(xlabel='Checkerboard square side (km)',ylabel='Median hidden-field RMSE (nT)');axs[1].set(xlabel='Checkerboard square side (km)',ylabel='Median skill versus visible-mean fill');axs[0].legend(frameon=False,fontsize=11);axs[1].axhline(0,c='grey',ls=':')
 for ax in axs:ax.grid(alpha=.15)
 save(fig,'reconstruction')
 # A training curve reports the actual optimisation budget, rather than interpreting fast training as convergence.
 tr=pd.read_json(R/'training.jsonl',lines=True);fig,ax=plt.subplots(figsize=(9,3.6));ax.plot(tr.step,tr.train_recent,label='Recent training batches');ax.plot(tr.step,tr.val,label='Fixed checkpoint validation');ax.set(xlabel='Optimizer steps (16 patches per step)',ylabel='Normalized hidden-pixel MSE',ylim=(0,7));ax.legend(frameon=False);ax.grid(alpha=.15);save(fig,'training')
 print('field metrics complete',flush=True)

def load_main():
 files=sorted((R/'results').glob('*.csv'));assert len(files)==100,len(files);refs=sorted((R/'reference_results').glob('*.csv'));assert len(refs)==100;df=pd.concat([pd.read_csv(f) for f in files+refs],ignore_index=True);assert len(df)==15300;assert not df.duplicated(['mission','case','method']).any();assert np.isfinite(df.final_error_m).all();assert (df.groupby(['mission','method']).final_error_m.nunique().loc[(slice(None),['full','dr'])]==1).all()
 df['eligible']=df.gap_fraction*801>=10-1e-6;df.to_csv(R/'mission_metrics.csv',index=False);rows=[]
 for (cid,method),g in df.groupby(['case','method']):
  e=g[g.eligible];base=dict(case=cid,method=method,geometry=g.geometry.iloc[0],side_km=g.side_km.iloc[0],n=len(g),n_exposed=len(e),median_gap_rms_m=e.gap_rms_m.median(),p95_gap_rms_m=e.gap_rms_m.quantile(.95),median_gap_peak_m=e.gap_peak_m.median(),p95_gap_peak_m=e.gap_peak_m.quantile(.95),median_exit_m=e.gap_exit_error_m.median(),median_final_m=g.final_error_m.median(),p95_final_m=g.final_error_m.quantile(.95),final_within100=(g.final_error_m<=100).mean(),gap_coverage=e.gap_coverage.mean(),coverage=g.coverage.mean(),wrong_confident_fraction=g.wrong_confident_fraction.mean(),median_updates=g.updates.median(),observed_recoveries=g.observed_recoveries.sum(),censored_recoveries=g.censored_recoveries.sum(),median_observed_recovery_s=g.median_observed_recovery_s.median(),median_max_gap_run_km=g.max_gap_run_km.median());rows.append(base)
 s=pd.DataFrame(rows);s.to_csv(R/'summary.csv',index=False);return df,s

def inference(df):
 plan=json.loads((R/'NAV_PLAN.json').read_text());corners=np.load(R/'data/navigation_windows.npz')['test_corners'];centre=(corners+63.5)*.2;lab=np.floor(centre/32).astype(int);labels=[tuple(lab[mid%32]) for mid in range(100)];unique=sorted(set(labels));cluster=np.array([unique.index(x) for x in labels]);K=len(unique);rng=np.random.default_rng(plan['stat_seed']);W=rng.multinomial(K,np.ones(K)/K,size=plan['bootstrap_draws']);contrasts=[];vectors=[]
 for cid in range(17):
  pivot=df[df.case.eq(cid)].pivot(index='mission',columns='method',values='gap_rms_m');eligible=df[df.case.eq(cid)&df.method.eq('full')].set_index('mission').eligible.reindex(range(100)).values
  for name in ['small','wide','safe']:
   for baseline in ['empty','empty_skip']:
    v=np.log((pivot[name].values+1)/(pivot[baseline].values+1));v[~eligible]=np.nan;g=np.isfinite(v);sums=np.bincount(cluster,weights=np.where(g,v,0),minlength=K);counts=np.bincount(cluster,weights=g.astype(float),minlength=K);den=W@counts;boot=np.divide(W@sums,den,out=np.full(len(W),np.nan),where=den>0);estimate=np.nanmean(v);se=np.nanstd(boot,ddof=1);case=CASES[cid];contrasts.append(dict(case=cid,geometry=case['geometry'],side_km=case['side_km'],method=name,baseline=baseline,n=int(g.sum()),blocks=K,mean_log_ratio=estimate,geometric_ratio=np.exp(estimate),bootstrap_se=se,pointwise_lower=np.nanquantile(boot,.05),pointwise_upper=np.nanquantile(boot,.95),per_flight_harm_rate=float(np.mean(v[g]>0)),practical_harm_plus20_rate=float(np.mean(pivot[name].values[g]-pivot[baseline].values[g]>20))));vectors.append(boot)
 c=pd.DataFrame(contrasts);B=np.array(vectors).T;primary=c.geometry.eq('checkerboard').values;std=(B[:,primary]-c.loc[primary,'mean_log_ratio'].values)/np.maximum(c.loc[primary,'bootstrap_se'].values,1e-12);qlo=float(np.nanquantile(np.nanmax(std,axis=1),.95));qhi=float(np.nanquantile(np.nanmax(-std,axis=1),.95));c['sim_lower_log']=np.nan;c['sim_upper_log']=np.nan;c.loc[primary,'sim_lower_log']=c.loc[primary,'mean_log_ratio']-qlo*c.loc[primary,'bootstrap_se'];c.loc[primary,'sim_upper_log']=c.loc[primary,'mean_log_ratio']+qhi*c.loc[primary,'bootstrap_se'];c['sim_harm']=c.sim_lower_log>0;c.to_csv(R/'paired_contrasts.csv',index=False)
 crossover=[]
 for name in ['small','wide','safe']:
  for baseline in ['empty','empty_skip']:
   g=c[c.geometry.eq('checkerboard')&c.method.eq(name)&c.baseline.eq(baseline)].sort_values('side_km');a=g.sim_harm.values;cut=None
   for i in range(len(a)-1):
    if a[i:].all():cut=float(g.side_km.iloc[i]);break
   crossover.append(dict(method=name,baseline=baseline,first_persistent_harm_km=cut,harm_widths_km=g.loc[g.sim_harm,'side_km'].tolist()))
 inference=dict(blocks=K,block_centres_ij=[list(map(int,x)) for x in unique],bootstrap_draws=5000,family_comparisons=int(primary.sum()),max_t_lower_quantile=qlo,max_t_upper_quantile=qhi,crossovers=crossover,geographical_claim='conditional on one survey; centre-block resampling approximates overlapping-patch dependence')
 (R/'inference.json').write_text(json.dumps(inference,indent=2));return c,inference

def main_figures(df,s,c):
 for geometry,stem in [('checkerboard','checkerboard_scaling'),('square','square_scaling'),('corridor','corridor_scaling')]:
  fig,axs=plt.subplots(1,2,figsize=(11,4.2))
  for method in METHODS:
   if method=='dr':continue
   g=s[s.geometry.eq(geometry)&s.method.eq(method)].sort_values('side_km');axs[0].plot(g.side_km,g.median_gap_rms_m,'o-',color=COL[method],label=NAMES[method],ls='--' if method=='empty_skip' else '-');axs[1].plot(g.side_km,g.median_final_m,'o-',color=COL[method],ls='--' if method=='empty_skip' else '-')
  axs[0].set(xlabel='Missing length (km)' if geometry=='corridor' else 'Hole square side (km)',ylabel='Median per-mission in-gap RMS error (m)');axs[1].set(xlabel=axs[0].get_xlabel(),ylabel='Median position error at 20 km (m)');axs[0].legend(frameon=False,fontsize=10.5,loc='lower left',bbox_to_anchor=(0,1.02),ncol=3)
  for ax in axs:ax.grid(alpha=.15)
  save(fig,stem)
 fig,axs=plt.subplots(1,2,figsize=(11,4.2),sharey=True)
 for ax,baseline in zip(axs,['empty','empty_skip']):
  for method in ['small','wide','safe']:
   g=c[c.geometry.eq('checkerboard')&c.method.eq(method)&c.baseline.eq(baseline)].sort_values('side_km');x=g.side_km.values;y=np.exp(g.mean_log_ratio.values);ax.plot(x,y,'o-',c=COL[method],label=NAMES[method]);ax.fill_between(x,np.exp(g.sim_lower_log.values),np.exp(g.sim_upper_log.values),color=COL[method],alpha=.12)
  ax.axhline(1,c='black',ls=':');ax.set(title=NAMES[baseline]+' baseline',xlabel='Checkerboard square side (km)',yscale='log');ax.grid(alpha=.15)
 axs[0].set_ylabel('Paired geometric error ratio (fill / empty)');axs[0].legend(frameon=False,fontsize=11);save(fig,'paired_harm')
 fig,axs=plt.subplots(1,2,figsize=(11,4.2))
 for method in METHODS:
  if method=='dr':continue
  g=s[s.geometry.eq('checkerboard')&s.method.eq(method)].sort_values('side_km');axs[0].plot(g.side_km,g.gap_coverage*100,'o-',c=COL[method],label=NAMES[method]);axs[1].plot(g.side_km,g.p95_gap_rms_m,'o-',c=COL[method])
 axs[0].axhline(95,c='grey',ls=':');axs[0].set(xlabel='Checkerboard square side (km)',ylabel='Truth inside nominal 95% radius, in gaps (%)');axs[1].set(xlabel='Checkerboard square side (km)',ylabel='Empirical 95th percentile of mission gap RMS (m)');axs[0].legend(frameon=False,fontsize=10.5,loc='lower left',bbox_to_anchor=(0,1.02),ncol=3)
 for ax in axs:ax.grid(alpha=.15)
 save(fig,'confidence_tails')
 fig,axs=plt.subplots(1,2,figsize=(11,4.2))
 for method in METHODS+['gaussian','linear']:
  g=df[df.case.eq(6)&df.method.eq(method)&df.eligible];v=np.sort(g.gap_rms_m);axs[0].step(v,np.arange(1,len(v)+1)/len(v),where='post',c=COL[method],label=NAMES[method]);v=np.sort(g.final_error_m);axs[1].step(v,np.arange(1,len(v)+1)/len(v),where='post',c=COL[method])
 axs[0].set(xlabel='In-gap RMS error (m), 8 km checkerboards',ylabel='Fraction of exposed missions',xscale='log');axs[1].set(xlabel='Error at 20 km (m), same exposed missions',ylabel='Fraction of exposed missions',xscale='log');axs[0].legend(frameon=False,fontsize=10.5,loc='lower left',bbox_to_anchor=(0,1.02),ncol=3)
 for ax in axs:ax.grid(alpha=.15)
 save(fig,'distributions')
 # Fixed mission zero, chosen before looking at error. Do not select a dramatic or a successful run.
 data=np.load(R/'inputs/m000.npz');fig,axs=plt.subplots(2,5,figsize=(12.5,6),gridspec_kw={"width_ratios":[1,1,1,1,.055]})
 for rr,cid in enumerate([6,13]):
  d=np.load(filename('test',0,0,cid));lo,hi=np.quantile(d['full'],[.02,.98])
  for ax,method in zip(axs[rr,:4],['full','empty','small','wide']):
   z=d['full'] if method=='full' else np.where(d['hidden'],np.nan,d['empty']) if method=='empty' else d[method];im=ax.imshow(z,origin='lower',extent=[-.1,25.5,-.1,25.5],cmap='RdBu_r',vmin=lo,vmax=hi);tr=np.load(R/'traces'/f'm000_c{cid:02d}_{method}_n16384.npz');ax.plot(data['truth'][:,0],data['truth'][:,1],c='black',lw=1.1);ax.plot(tr['out'][:,0],tr['out'][:,1],c='#00cfad',lw=.9);ax.set(title=NAMES[method],xlabel='Local easting (km)',ylabel='Local northing (km)')
  fig.colorbar(im,cax=axs[rr,4],label='Field (nT)')
 save(fig,'map_paths')
 fig,axs=plt.subplots(2,1,figsize=(10,6),sharex=True)
 for ax,cid in zip(axs,[6,13]):
  d=np.load(R/'traces'/f'm000_c{cid:02d}_full_n16384.npz');h=d['hidden'];trans=np.diff(np.r_[False,h,False].astype(int));beg=np.where(trans==1)[0];end=np.where(trans==-1)[0]
  for a,b in zip(beg,end):ax.axvspan(a*.025,min(20,b*.025),color='#bac3d0',alpha=.3)
  for method in METHODS:
   tr=np.load(R/'traces'/f'm000_c{cid:02d}_{method}_n16384.npz');ax.plot(data['distance'],tr['error'],c=COL[method],lw=1.2,label=NAMES[method])
  ax.set(title='8 km checkerboard' if cid==6 else '8 km isolated square',ylabel='Position error (m)',yscale='log');ax.grid(alpha=.15)
 axs[0].legend(frameon=False,fontsize=10.5,ncol=4);axs[1].set_xlabel('True distance flown (km)');save(fig,'example_evolution')
 # The radius is a conditional estimate, not a global map-match probability.
 fig,axs=plt.subplots(1,3,figsize=(11,3.5),sharey=True)
 for ax,method in zip(axs,['full','empty','wide']):
  tr=np.load(R/'traces'/f'm000_c06_{method}_n16384.npz');e=tr['error'];radius=tr['out'][:,2]*1000;ax.plot(data['distance'],e,c=COL[method],label='Actual error');ax.plot(data['distance'],radius,c='grey',ls='--',label='Nominal 95% radius');ax.fill_between(data['distance'],e,radius,where=e>radius,color='#d64a4a',alpha=.2);ax.set(title=NAMES[method],xlabel='Distance flown (km)',yscale='log');ax.grid(alpha=.15)
 axs[0].set_ylabel('Metres');axs[0].legend(frameon=False,fontsize=10.5);save(fig,'uncertainty_example')
 fig,axs=plt.subplots(1,2,figsize=(11,4))
 for ax,geo in zip(axs,['checkerboard','square']):
  for method in ['full','empty','wide','gaussian','linear']:
   g=s[s.geometry.eq(geo)&s.method.eq(method)].sort_values('side_km');ax.plot(g.side_km,g.median_gap_rms_m,'o-',c=COL[method],label=NAMES[method])
  ax.set(title=geo.capitalize(),xlabel='Hole square side (km)',ylabel='Median in-gap RMS error (m)');ax.grid(alpha=.15)
 axs[0].legend(frameon=False,fontsize=11);save(fig,'reference_navigation')
 # Separate depth from duration: matched 0.8 km-wide corridors versus equally long square holes.
 fig,axs=plt.subplots(1,2,figsize=(11,4))
 for method in ['full','empty','small','wide','safe']:
  for geo,ls in [('square','-'),('corridor','--')]:
   g=s[s.geometry.eq(geo)&s.method.eq(method)&s.side_km.isin([3.2,6.4,8])].sort_values('side_km');axs[0].plot(g.side_km,g.median_gap_rms_m,'o'+ls,c=COL[method],label=NAMES[method]+(' square' if geo=='square' else ' corridor'))
 g=df[df.method.eq('full')].groupby('case').agg(exposed=('eligible','sum'),median_run=('max_gap_run_km','median'));axs[1].bar(np.arange(17),g.median_run,color=['#12616d']*7+['#dd8a21']*7+['#448b53']*3);axs[1].set_xticks(np.arange(17),[str(CASES[i]['side_km']) for i in range(17)],rotation=60);axs[1].set(xlabel='Checkerboards  |  squares  |  narrow corridors (km)',ylabel='Median longest uninterrupted missing run (km)');axs[0].set(xlabel='Longitudinal missing length (km)',ylabel='Median in-gap RMS error (m)');
 from matplotlib.lines import Line2D
 handles=[Line2D([0],[0],color=COL[m],label=NAMES[m]) for m in ['full','empty','small','wide','safe']]+[Line2D([0],[0],color='black',ls=ls,label=label) for ls,label in [('-','Square'),('--','Corridor')]]
 axs[0].legend(handles=handles,frameon=False,fontsize=10);save(fig,'depth_duration')

def numeric_audit(df):
 files=sorted((R/'audit').glob('*.csv'));assert len(files)==10,len(files);refs=sorted((R/'reference_audit').glob('*.csv'));assert len(refs)==10;a=pd.concat([pd.read_csv(f) for f in files+refs],ignore_index=True);assert len(a)==1700;a.to_csv(R/'audit_metrics.csv',index=False);paired=df.merge(a,on=['mission','case','method'],suffixes=('_16k','_65k'),validate='one_to_one');paired['gap_abs_change_m']=abs(paired.gap_rms_m_16k-paired.gap_rms_m_65k);paired['final_abs_change_m']=abs(paired.final_error_m_16k-paired.final_error_m_65k);paired.to_csv(R/'particle_paired.csv',index=False);rows=[]
 for (cid,method),g in paired.groupby(['case','method']):rows.append(dict(case=cid,method=method,n=len(g),median_gap_16k_m=g.gap_rms_m_16k.median(),median_gap_65k_m=g.gap_rms_m_65k.median(),median_gap_abs_change_m=g.gap_abs_change_m.median(),max_gap_abs_change_m=g.gap_abs_change_m.max(),median_final_abs_change_m=g.final_abs_change_m.median(),max_final_abs_change_m=g.final_abs_change_m.max()))
 summary=pd.DataFrame(rows);summary.to_csv(R/'particle_summary.csv',index=False)
 contrasts=[]
 for cid in range(17):
  for baseline in ['empty','empty_skip']:
   for method in ['small','wide','safe']:
    vals=[]
    for sample,col in [(df[df.mission.isin(a.mission.unique())],'16k'),(a,'65k')]:
     p=sample[sample.case.eq(cid)].pivot(index='mission',columns='method',values='gap_rms_m');valid=sample[sample.case.eq(cid)&sample.method.eq('full')].set_index('mission').gap_fraction*801>=10;v=np.log((p[method]+1)/(p[baseline]+1));vals.append(float(v[valid].mean()))
    contrasts.append(dict(case=cid,method=method,baseline=baseline,log_ratio_16k=vals[0],log_ratio_65k=vals[1],sign_changed=bool(vals[0]*vals[1]<0)))
 ac=pd.DataFrame(contrasts);ac.to_csv(R/'audit_contrasts.csv',index=False)
 # All overtrust comparisons use the same 10 audit missions, never the main cohort's median.
 ad=a.groupby(['case','method']).agg(n=('mission','size'),median_gap_rms_m=('gap_rms_m','median'),median_final_m=('final_error_m','median'),coverage=('coverage','mean'),mean_inlier=('mean_inlier','mean'),median_updates=('updates','median')).reset_index();ad.to_csv(R/'audit_summary.csv',index=False)
 fig,axs=plt.subplots(1,2,figsize=(11,4))
 for method in ['full','empty','small','wide','safe']:
  g=paired[paired.method.eq(method)];axs[0].scatter(g.gap_rms_m_16k,g.gap_rms_m_65k,c=COL[method],label=NAMES[method],s=12,alpha=.5)
 lim=max(axs[0].get_xlim()[1],axs[0].get_ylim()[1]);axs[0].plot([0,lim],[0,lim],':',c='grey');axs[0].set(xlabel='In-gap RMS, 16,384 particles (m)',ylabel='Same 10 missions, 65,536 particles (m)');axs[0].legend(frameon=False,fontsize=10.5)
 for method in ['empty','wide','safe','naive']:
  g=ad[ad['case'].lt(7)&ad.method.eq(method)].sort_values('case');axs[1].plot([CASES[i]['side_km'] for i in g['case']],g.median_gap_rms_m,'o-',c=COL[method],label=NAMES[method])
 axs[1].set(xlabel='Checkerboard side (km)',ylabel='Audit-cohort median in-gap RMS (m)');axs[1].legend(frameon=False,fontsize=10.5,loc='lower left',bbox_to_anchor=(0,1.02),ncol=2);save(fig,'numerics_trust');return paired,ac

def verify(df,inf):
 plan=json.loads((R/'NAV_PLAN.json').read_text());hashes={}
 for mid in range(100):
  d=np.load(R/'inputs'/f'm{mid:03d}.npz');h=hashlib.sha256()
  for key in sorted(d.files):v=d[key];h.update(str((key,v.dtype.str,v.shape)).encode());h.update(v.tobytes())
  hashes[str(mid)]=h.hexdigest()
 before=R/'validation/inputs_before_audit.json'
 if before.exists():
  expected=json.loads(before.read_text());assert expected==hashes
 for name,digest in plan['source_hashes'].items():assert hashlib.sha256((R/name).read_bytes()).hexdigest()==digest,name
 for name,digest in json.loads((R/'validation/performance_revision.json').read_text())['hashes'].items():assert hashlib.sha256((R/name).read_bytes()).hexdigest()==digest,name
 verify=dict(main_rows=len(df),unique_main_filter_propagations=12100,unique_audit_filter_propagations=1380,audit_rows=1700,missions=100,unique_geographic_patches=32,spatial_centre_blocks=inf['blocks'],independent_surveys=1,full_and_dr_controls_exact_across_conditions=True,source_hashes_match=True,input_hashes_preserved_across_audit=before.exists(),finite_endpoint_errors=True,exposure_range=[int(x) for x in df[df.method.eq('full')].groupby('case').eligible.sum().agg(['min','max'])]);(R/'verification.json').write_text(json.dumps(verify,indent=2));return verify

def main():
 df,s=load_main();c,inf=inference(df);main_figures(df,s,c);numeric_audit(df);v=verify(df,inf);print(json.dumps(inf,indent=2));print(v)
if __name__=='__main__':
 p=argparse.ArgumentParser();p.add_argument('--fields',action='store_true');args=p.parse_args();field_metrics() if args.fields else main()
