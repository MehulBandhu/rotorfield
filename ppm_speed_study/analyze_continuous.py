"""Summaries and figures for the frozen continuous-navigation evaluation."""
import os
os.environ.setdefault('MPLCONFIGDIR','/private/tmp/ppm_mpl')
from pathlib import Path
import json
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.colors import TwoSlopeNorm
import stress as q
P=Path(__file__).resolve().parent;R=P/'realistic_navigation';COL=['#c17d24','#b34d74','#087f93','#5864af'];NAMES=['PPM-Lite','Toroid 0.5 Hz','Toroid 1 Hz','Toroid 2 Hz'];CASES=[c[0] for c in q.CASES]
plt.rcParams.update({'font.family':'DejaVu Sans','font.size':10,'axes.spines.top':False,'axes.spines.right':False,'axes.titleweight':'bold'})
def save(fig,name,caption):
 fig.set_layout_engine('constrained',rect=(0,.055,1,.94));fig.text(.035,.012,caption,fontsize=8,color='#52616b');fig.savefig(R/'figures'/f'{name}.png',dpi=160,bbox_inches='tight');fig.savefig(R/'figures'/f'{name}.pdf',bbox_inches='tight');plt.close(fig)

def endpoint(a):return a.sort_values('time_s').groupby(['route','case','scenario','speed'],sort=False,as_index=False).tail(1).copy()
def quantile(a,p):
 a=np.sort(np.where(np.isfinite(a),a,np.inf))
 if p==.5:return float(np.median(a))
 return float(a[min(len(a)-1,int(np.ceil(p*len(a)))-1)])
def summarize(a,keys):
 rows=[]
 for key,g in a.groupby(keys):
  if not isinstance(key,tuple):key=(key,)
  row=dict(zip(keys,key));row.update(n=len(g),median_m=quantile(g.error_m.to_numpy(),.5),p95_m=quantile(g.error_m.to_numpy(),.95),fraction_within200=float((g.error_m<=200).mean()),coverage95=float(g.covered.mean()),mean_p200=float(g.p200.mean()),declared=int(g.declared.sum()),wrong_declared=int(g.wrong_fix.sum()),no_solution=int(g.error_m.isna().sum()),dr_median_m=quantile(g.dr_error_m.to_numpy(),.5),median_r95_m=float(g.r95_m.median()))
  rows.append(row)
 return pd.DataFrame(rows)

def analyze(require_complete=True):
 manifests=pd.read_csv(R/'results/route_manifest.csv');track=pd.concat([pd.read_csv(p) for p in sorted((R/'tracking').glob('*.csv'))],ignore_index=True);regional=pd.concat([pd.read_csv(p) for p in sorted((R/'regional').glob('*.csv'))],ignore_index=True)
 track=track[track.split.eq('evaluation')];regional=regional[regional.split.eq('evaluation')];et=endpoint(track);er=endpoint(regional)
 if require_complete:
  assert len(et)==4800 and len(er)==400
  assert (et.groupby(['case','scenario','speed']).size()==100).all();assert (er.groupby('case').size()==100).all()
 et.to_csv(R/'results/tracking_endpoints.csv',index=False);er.to_csv(R/'results/regional_endpoints.csv',index=False)
 st=summarize(et,['scenario','case','speed']);sr=summarize(er,['case']);st.to_csv(R/'results/tracking_summary.csv',index=False);sr.to_csv(R/'results/regional_summary.csv',index=False)
 # Geographic cluster bootstrap; route placements within 30 km cells share resampling weight.
 joined=et.merge(manifests[['route','cluster']],on='route');rng=np.random.default_rng(2026112819);ci=[]
 for keys,g in joined.groupby(['scenario','case','speed']):
  clusters=g.cluster.unique();vals=[];covers=[];pool={k:g.loc[g.cluster.eq(k),['error_m','covered']].assign(error_m=lambda v:v.error_m.fillna(np.inf)).to_numpy(dtype=float) for k in clusters}
  for _ in range(1000):
   sample=rng.choice(clusters,len(clusters),replace=True);v=np.concatenate([pool[k] for k in sample]);vals.append(quantile(v[:,0],.5));covers.append(v[:,1].mean())
  ci.append(dict(scenario=keys[0],case=keys[1],speed=keys[2],clusters=len(clusters),median_low=float(np.quantile(vals,.025)),median_high=float(np.quantile(vals,.975)),coverage_low=float(np.quantile(covers,.025)),coverage_high=float(np.quantile(covers,.975))))
 pd.DataFrame(ci).to_csv(R/'results/cluster_intervals.csv',index=False)
 # All placements, selected without outcome information.
 d=q.load_data();paths=np.load(R/'routes.npz')['paths']
 gy,gx=np.gradient(np.nan_to_num(d['z']),.0375);gradrows=[]
 for rid,(ds,xx,yy) in enumerate(paths):
  east=q.s.lookup(gx,xx,yy);north=q.s.lookup(gy,xx,yy);along=(east*np.gradient(xx,ds)+north*np.gradient(yy,ds))*.001
  gradrows.append(dict(route=rid,split='development' if rid<20 else 'evaluation',median_abs_nt_m=float(np.median(abs(along))),p95_abs_nt_m=float(np.quantile(abs(along),.95)),max_abs_nt_m=float(np.max(abs(along)))))
 pd.DataFrame(gradrows).to_csv(R/'results/route_gradients.csv',index=False)
 del gx,gy
 fig,ax=plt.subplots(figsize=(10,10));z=d['z'][::5,::5];ax.imshow(z,origin='lower',extent=[0,d['z'].shape[1]*.0375,0,d['z'].shape[0]*.0375],cmap='RdBu_r',vmin=-350,vmax=350,alpha=.55)
 for rid,(_,x,y) in enumerate(paths):
  dev=rid<20;ax.plot(x,y,c='#687887' if dev else COL[rid%4],lw=.6 if dev else 1.1,alpha=.5 if dev else .9)
 for i,label in enumerate(['Straight','Broad sine','Tighter sine','Two-frequency curve']):ax.plot([],[],c=COL[i],label=label)
 ax.plot([],[],c='#687887',label='Reserved development routes');ax.legend(loc='lower right');ax.set(xlabel='East from grid origin (km)',ylabel='North from grid origin (km)',aspect='equal',title='20 reserved development routes and 100 evaluation routes')
 save(fig,'01_routes','Actual GSI anomaly map. Evaluation centers are >=8 km from development centers; route footprints may overlap. Colors identify four path families.')
 # Same old observations, no selection of best particle count.
 fig,axes=plt.subplots(2,2,figsize=(12,8))
 for col,ci0 in enumerate([0,2]):
  a=pd.read_csv(P/'visual_audit/results/animation_frames.csv');old=a[a.case.eq(CASES[ci0])];axes[0,col].plot(old.distance_km,old.error_m,c='#88939c',ls='--',lw=2,label='Old fixed translation')
  for n,c0 in zip([32768,65536,131072],['#bd873c','#168b9a','#6e63ad']):
   a=pd.read_csv(R/'results'/f'paired_c{ci0}_n{n}.csv');axes[0,col].plot(a.distance_km,a.error_m,c=c0,label=f'Continuous: {n:,} particles');axes[1,col].plot(a.distance_km,np.degrees(a.heading_rad),c=c0)
  axes[0,col].axhline(200,c='black',lw=.7,ls=':');axes[0,col].set(yscale='log',ylabel='Current position error (m)',title=NAMES[ci0]);axes[0,col].legend(fontsize=8);axes[1,col].set(xlabel='Distance (km)',ylabel='Estimated heading correction (degrees)')
 save(fig,'02_original_trial','Original trial 0, identical sensor observations and starting prior. All three particle counts retained. Heading correction can evolve; convergence is not assumed.')
 fig,axes=plt.subplots(1,2,figsize=(12,5))
 for ax,scenario in zip(axes,['independent','mismatch']):
  for i,case in enumerate(CASES):
   g=st[st.case.eq(case)&st.scenario.eq(scenario)].sort_values('speed');ax.plot(g.speed,g.median_m,'o-',c=COL[i],label=NAMES[i]);ax.plot(g.speed,g.p95_m,':',c=COL[i],alpha=.7)
  dr=st[st.case.eq(CASES[0])&st.scenario.eq(scenario)].sort_values('speed');ax.plot(dr.speed,dr.dr_median_m,'--',c='#7e8992',label='DR median');ax.set(xlabel='Speed (m/s)',ylabel='Endpoint error (m)',yscale='log',title=scenario.capitalize());ax.legend(fontsize=8)
 save(fig,'03_tracking','100 evaluation routes per point. Solid: median; dotted: empirical P95. Current-position errors at the common 10 km deadline. No failure tail removed.')
 fig,axes=plt.subplots(2,2,figsize=(12,9))
 for col,scenario in enumerate(['independent','mismatch']):
  ax=axes[0,col]
  for i,case in enumerate(CASES):
   g=et[et.case.eq(case)&et.scenario.eq(scenario)&et.speed.eq(60)];x=np.sort(g.error_m.fillna(np.inf));ax.step(x,np.arange(1,len(x)+1)/len(x),where='post',c=COL[i],label=NAMES[i])
  ax.axvline(200,c='k',lw=.7,ls=':');ax.set(xscale='log',xlabel='Endpoint error (m)',ylabel='Fraction at or below error',title=f'{scenario.capitalize()} / 60 m/s');ax.legend(fontsize=8)
  ax=axes[1,col]
  for i,case in enumerate(CASES):
   g=et[et.case.eq(case)&et.scenario.eq(scenario)&et.speed.eq(60)];ax.scatter(g.r95_m,g.error_m,c=COL[i],s=13,alpha=.6)
  ax.plot([1,10000],[1,10000],'k:',lw=.8);ax.set(xscale='log',yscale='log',xlabel='Reported 95% radius (m)',ylabel='Actual error (m)',title='Above diagonal: truth outside reported radius')
 save(fig,'04_errors_and_coverage','Each curve and sensor scatter contains all 100 evaluation endpoints. A narrow reported uncertainty does not establish accuracy. Failed solutions remain in the summary denominator.')
 fig,axes=plt.subplots(1,2,figsize=(12,5))
 for i,case in enumerate(CASES):
  g=er[er.case.eq(case)];axes[0].step(np.sort(g.error_m.fillna(np.inf)),np.arange(1,len(g)+1)/len(g),where='post',c=COL[i],label=NAMES[i]);axes[1].bar(i-.17,g.covered.mean()*100,width=.32,color=COL[i]);axes[1].bar(i+.17,g.fraction_within200.mean()*100 if 'fraction_within200' in g else (g.error_m<=200).mean()*100,width=.32,color=COL[i],alpha=.4)
 axes[0].set(xscale='log',xlabel='Endpoint error (m)',ylabel='Fraction at or below error',title='Regional acquisition / 25 m/s');axes[0].legend(fontsize=8);axes[1].axhline(95,color='k',ls=':',lw=.8);axes[1].set(xticks=range(4),xticklabels=['Lite','.5 Hz','1 Hz','2 Hz'],ylim=(0,105),ylabel='Percent of 100 routes',title='Solid: 95% coverage / pale: within 200 m')
 save(fig,'05_regional','Uniform 20 x 20 km prior; continuous joint position/heading/speed hypotheses. 65,536 particles. Finite particle support and confidence calibration are evaluated, not presumed adequate.')
 wave=pd.read_csv(R/'results/waveform_summary.csv');fig,axes=plt.subplots(1,2,figsize=(12,5))
 for i,case in enumerate(CASES):
  for grad,ls in [(.5,'-'),(2.,'--')]:
   g=wave[wave.case.eq(case)&wave.gradient_nt_m.eq(grad)];axes[0].plot(g.speed,g.bias_nt-float(g.loc[g.speed.eq(0),'bias_nt'].iloc[0]),c=COL[i],ls=ls,label=NAMES[i] if grad==.5 else None);axes[1].plot(g.speed,g.rms_nt,c=COL[i],ls=ls)
 axes[0].set(xlabel='Speed (m/s)',ylabel='Additional bias due to motion (nT)',title='Reference precession estimator');axes[0].legend(fontsize=8);axes[1].set(xlabel='Speed (m/s)',ylabel='Reading RMS error (nT)',title='Includes supplied buffered noise')
 save(fig,'06_waveform','256 synthetic signals per point. Solid: 0.5 nT/m along-track gradient; dashed: 2 nT/m. RMS includes low-quality fits. Relaxation times and noise decomposition are model values.')
 alt=pd.read_csv(R/'results/altitude_endpoints.csv');fig,axes=plt.subplots(1,2,figsize=(12,5))
 for col,ci0 in enumerate([0,2]):
  for h,marker in [(10,'o'),(20,'s')]:
   for rid in range(20,24):
    g=alt[alt.case.eq(CASES[ci0])&alt.route.eq(rid)&alt.height_above_survey_m.eq(h)].set_index('height_model');axes[col].plot([0,1],[g.loc['survey_height','error_m'],g.loc['known_height','error_m']],marker=marker,alpha=.7)
  axes[col].set(xticks=[0,1],xticklabels=['Survey-height\nmap','Known-height\nmap'],ylabel='Endpoint error (m)',title=NAMES[ci0],yscale='log')
 save(fig,'07_altitude','Four preselected evaluation routes at 25 m/s; circle: 10 m above survey, square: 20 m. Planar upward continuation with exact known height; no terrain/barometer validation implied.')
 wn=pd.read_csv(R/'results/waveform_navigation_endpoints.csv');fig,axes=plt.subplots(1,2,figsize=(12,5))
 for col,ci0 in enumerate([0,2]):
  for speed,marker in [(25,'o'),(60,'s')]:
   for rid in range(20,24):
    g=wn[wn.case.eq(CASES[ci0])&wn.route.eq(rid)&wn.speed.eq(speed)].set_index('scenario');axes[col].plot([0,1],[g.loc['uniform_window','error_m'],g.loc['phase_weighted_window','error_m']],marker=marker,alpha=.7)
  axes[col].set(xticks=[0,1],xticklabels=['Uniform-window\nmodel','Phase-weighted\ntiming'],ylabel='Endpoint error (m)',yscale='log',title=NAMES[ci0])
 save(fig,'08_waveform_navigation','Actual reference frequency estimates drive these 32 navigation runs. Four preselected routes: circle 25 m/s, square 60 m/s. This small cohort is a diagnostic, not a sensor ranking.')
 archived=pd.read_csv(R/'results/archived_estimator_summary.csv');calarch=pd.read_csv(R/'results/archived_estimator_calibration.csv');fig,axes=plt.subplots(1,2,figsize=(12,5))
 for ax,grad in zip(axes,[.5,2.]):
  ref=wave[wave.speed.eq(60)&wave.gradient_nt_m.eq(grad)].set_index('case');old=archived[archived.speed.eq(60)&archived.gradient_nt_m.eq(grad)].set_index('case')
  ax.bar(np.arange(4)-.18,[ref.loc[k,'rms_nt'] for k in CASES],width=.34,color=COL,label='Reference tone fit')
  ax.bar(np.arange(4)+.18,[old.loc[k,'rms_nt'] for k in CASES],width=.34,color=COL,alpha=.4,label='Archived crossing fit')
  ax.set(xticks=np.arange(4),xticklabels=['Lite','.5 Hz','1 Hz*','2 Hz*'],ylabel='Reading RMS error (nT)',title=f'{grad:g} nT/m gradient / 60 m/s');ax.legend(fontsize=8)
 save(fig,'09_estimator_sensitivity','Archived STM32 DSP, not confirmed Pico firmware. *Clean-noise budget was not reproduced on independent calibration draws. Model sensitivities, not hardware performance.')
 checks=[]
 for p in sorted((R/'results').glob('countcheck*.csv')):checks.append(pd.read_csv(p).iloc[-1])
 pd.DataFrame(checks).to_csv(R/'results/particle_count_endpoints.csv',index=False)
 outside=[]
 for p in sorted((R/'results').glob('outside_2[0-3]_*.csv')):
  a=pd.read_csv(p);row=a.iloc[-1].to_dict();row['ever_wrong_fix']=a.wrong_fix.any();outside.append(row)
 pd.DataFrame(outside).to_csv(R/'results/outside_prior_endpoints.csv',index=False)
 print(st[st.speed.eq(60)].to_string(index=False));print(sr.to_string(index=False));print('Analysis complete')
if __name__=='__main__':analyze()
