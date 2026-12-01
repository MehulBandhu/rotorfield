"""Destination-error tables, paired geographic uncertainty, and measured sweep curves."""
import os
os.environ.setdefault('MPLCONFIGDIR','/private/tmp/ppm_mpl');os.environ.setdefault('OPENBLAS_NUM_THREADS','1')
from pathlib import Path
import json,hashlib
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import destination_sensitivity as ds
R=ds.R;P=ds.P;COL=['#c48324','#087f93'];HEADS=['Lite buffer','Toroid 1 Hz buffer'];NAMES=dict(zip(HEADS,['PPM-Lite','Toroid 1 Hz']))
UNITS=dict(map_error=('Residual spatial field amplitude (× reference)',1),heading=('Initial heading σ (degrees)',2),gyro=('Gyro drift σ (degrees/hour)',10),airspeed=('Airspeed scale σ (%)',2),wind=('Wind variation + estimate uncertainty (× reference)',1),height=('Barometer bias σ (m)',5),temporal=('Temporal field variation (× reference)',1),sensor=('Random sensor noise (× reference)',1),dropout=('Random readings lost (%)',100))
plt.rcParams.update({'font.size':10,'axes.spines.top':False,'axes.spines.right':False})

def q(v,p):
 v=np.sort(np.where(np.isfinite(v),v,np.inf));return np.median(v) if p==.5 else v[int(np.ceil(p*len(v)))-1]
def bootstrap_indices():
 m=pd.read_csv(P/'realistic_navigation/results/route_manifest.csv').set_index('route');blocks={}
 for i,mid in enumerate(range(1000,1100)):blocks.setdefault(str(m.loc[20+mid%100,'cluster']),[]).append(i)
 rng=np.random.default_rng(2026112714);keys=list(blocks);return [np.concatenate([blocks[k] for k in rng.choice(keys,len(keys),replace=True)]) for _ in range(2000)],len(keys)
def save(fig,name,note):
 fig.set_layout_engine('constrained',rect=(0,.045,1,.965));fig.text(.025,.009,note,fontsize=8,color='#4e6270')
 for ext in ['png','pdf']:fig.savefig(R/'figures'/f'{name}.{ext}',dpi=180,bbox_inches='tight')
 plt.close(fig)
def analyze():
 assert q(np.arange(1,101),.95)==95
 assert np.isfinite(q(np.r_[np.arange(95),[np.nan]*5],.95)) and np.isinf(q(np.r_[np.arange(94),[np.nan]*6],.95))
 cfg=json.loads((R/'PLAN.json').read_text())
 for f,h in cfg['sources'].items():assert hashlib.sha256((P/f).read_bytes()).hexdigest()==h,f
 fs=sorted((R/'results').glob('mission_*.csv'));assert len(fs)==100
 a=pd.concat([pd.read_csv(f) for f in fs],ignore_index=True);assert len(a)==cfg['total_runs'];assert not a.duplicated(['mission','job','case']).any();assert (a.groupby(['job','case']).size()==100).all();assert a.mission.between(1000,1099).all();assert (a.used<=a.attempts).all()
 a.to_csv(R/'results/all_runs.csv',index=False);idx,blocks=bootstrap_indices();rows=[]
 for (job,case),g in a.groupby(['job','case']):
  g=g.sort_values('mission');err=g.outbound_miss_m.fillna(np.inf).to_numpy();boot=np.array([np.median(err[i]) for i in idx]);success=(err<=100);bs=np.array([success[i].mean() for i in idx]);factor=g.factor.iloc[0];base=a[(a.job=='baseline')&(a['case']==case)].sort_values('mission').outbound_miss_m.fillna(np.inf).to_numpy();delta=np.array([np.median(base[i])-np.median(err[i]) for i in idx])
  rows.append(dict(job=job,case=case,factor=factor,level=g.level.iloc[0],n=len(g),arrivals=int(g.outbound_arrived.sum()),median_m=q(err,.5),p90_m=q(err,.9),p95_m=q(err,.95),within20=float((err<=20).mean()),within50=float((err<=50).mean()),within100=success.mean(),within200=float((err<=200).mean()),median_low=np.quantile(boot,.025),median_high=np.quantile(boot,.975),success_low=np.quantile(bs,.025),success_high=np.quantile(bs,.975),median_improvement_m=np.median(base)-np.median(err),improvement_low=np.quantile(delta,.025),improvement_high=np.quantile(delta,.975),height_unsupported=int(g.status.eq('height_outside_map_model').sum()),left_map=int(g.status.eq('left_map').sum()),timeout=int(g.status.eq('timeout').sum()),support_loss=int(g.status.eq('no_supported_particles').sum()),median_readings=g.used.median(),median_seconds=g.time_s.median(),clusters=blocks))
 s=pd.DataFrame(rows);s.to_csv(R/'results/summary.csv',index=False)
 # Every factor has exactly 13 actual levels, including the shared reference sample.
 curves=[]
 for factor in ds.LABELS:
  g=s[s.factor.eq(factor)].copy();b=s[s.job.eq('baseline')].copy();b['factor']=factor;b['level']=ds.DEFAULT[factor];g=pd.concat([g,b]);assert (g.groupby('case').size()==13).all();curves.append(g)
 c=pd.concat(curves,ignore_index=True);c.to_csv(R/'results/curves.csv',index=False)
 for metric,name,title in [('median_m','01_destination_sensitivity','Median true miss at point B'),('within100','02_destination_success','Probability of reaching B within 100 m'),('p95_m','03_destination_tail','95th-percentile true miss at point B')]:
  fig,axes=plt.subplots(3,3,figsize=(17,12))
  for ax,(factor,label) in zip(axes.flat,ds.LABELS.items()):
   unit,scale=UNITS[factor]
   for j,case in enumerate(HEADS):
    g=c[c.factor.eq(factor)&c['case'].eq(case)].sort_values('level');x=g.level.to_numpy()*scale;y=g[metric].to_numpy();y=y*100 if metric=='within100' else y;ax.plot(x,np.where(np.isfinite(y),y,np.nan),'o-',ms=3,lw=1.5,c=COL[j],label=NAMES[case])
    if metric in ['median_m','within100']:
     lo,hi=('success_low','success_high') if metric=='within100' else ('median_low','median_high');mult=100 if metric=='within100' else 1;ax.fill_between(x,g[lo].to_numpy()*mult,g[hi].to_numpy()*mult,color=COL[j],alpha=.12)
    if metric=='p95_m' and (~np.isfinite(y)).any():ax.scatter(x[~np.isfinite(y)],np.full(sum(~np.isfinite(y)),.95),marker='^',c=COL[j],transform=ax.get_xaxis_transform(),s=30)
   ax.axvline(ds.DEFAULT[factor]*scale,c='#667985',ls=':',lw=1)
   if factor=='gyro':ax.set_xscale('symlog',linthresh=10)
   ax.set(title=label,xlabel=unit,ylabel='Success (%)' if metric=='within100' else 'Destination miss (m)');ax.grid(alpha=.18)
   if metric=='within100':ax.set_ylim(0,105)
   else:ax.set_ylim(bottom=0)
  axes.flat[0].legend(fontsize=9);fig.suptitle(title,fontsize=18)
  note='100 paired missions per point; 13 measured levels. Dotted line: reference. Same nominal filter; one source varied at a time.'
  note+= ' Bands: 95% geographic block-bootstrap intervals; no fitted smoothing.' if metric!='p95_m' else ' Top triangles: unbounded P95 because >5% did not arrive. No confidence claim for individual tails.'
  save(fig,name,note)
 # Removing one source is an intervention, not an additive partition of total error.
 z=c[c.level.eq(0)].copy();z.to_csv(R/'results/source_removal.csv',index=False)
 fig,axes=plt.subplots(1,2,figsize=(14,7))
 for j,case in enumerate(HEADS):
  g=z[z['case'].eq(case)].set_index('factor').loc[list(ds.LABELS)];y=np.arange(len(g));axes[j].barh(y,g.median_improvement_m,color=COL[j],alpha=.8);axes[j].hlines(y,g.improvement_low,g.improvement_high,color='#354e60',lw=1.5);axes[j].axvline(0,c='black',lw=1);axes[j].set(yticks=y,yticklabels=list(ds.LABELS.values()),xlabel='Reduction in median destination miss (m)',title=NAMES[case]);axes[j].invert_yaxis()
 save(fig,'04_source_removal','Each source set to zero separately; other errors and filter unchanged. Paired 95% geographic bootstrap intervals. Benefits interact and must not be added.')
 fig,axes=plt.subplots(1,2,figsize=(13,6));packages=['baseline','calibrated_aiding','better_map','aiding_and_map','aiding_map_quiet_field','all_varied_errors_zero'];cl=['#334c60','#cf8c26','#169399','#875c9c','#4d8d59','#70757b']
 for j,case in enumerate(HEADS):
  for job,color in zip(packages,cl):
   err=np.sort(a[(a.job==job)&(a['case']==case)].outbound_miss_m.fillna(np.inf));axes[j].step(err,np.arange(1,101)/100,where='post',color=color,label={'baseline':'Reference','calibrated_aiding':'Aiding + calmer wind','better_map':'Better map','aiding_and_map':'Aiding + calmer wind + map','aiding_map_quiet_field':'Aiding + calmer wind + map + quiet field','all_varied_errors_zero':'All varied sources zero'}[job])
  axes[j].axvline(100,color='black',ls=':',lw=1);axes[j].set(xscale='log',xlabel='Actual destination miss (m)',ylabel='Fraction of all missions',title=NAMES[case],ylim=(0,1.02));axes[j].legend(fontsize=8)
 save(fig,'05_improvement_packages','Same 100 waypoint missions in every package. Nonarrivals remain in the denominator. Zero varied sources retains the original filter; it is not an accuracy floor or a buildable instrument claim.')
 fig,axes=plt.subplots(1,2,figsize=(13,5))
 for j,case in enumerate(HEADS):
  g=c[c.factor.eq('height')&c['case'].eq(case)].sort_values('level');axes[j].plot(g.level*5,g.height_unsupported,'o-',color=COL[j]);axes[j].set(xlabel='Barometer bias σ (m)',ylabel='Unsupported-height missions / 100',title=NAMES[case],ylim=(0,100));axes[j].axvline(5,c='#667985',ls=':')
 save(fig,'06_height_support','The magnetic-height model covers only 0–40 m above the survey plane. Leaving it is retained as unsupported, not interpreted as an aircraft crash or navigation-only miss.')
 pc=pd.read_csv(R/'results/particle_checks.csv');assert len(pc)==128;assert pc.mission.between(2000,2003).all();assert set(pc.particles)=={2048,4096,8192,16384}
 fig,axes=plt.subplots(2,4,figsize=(17,8));jobs=['baseline','map_error_zero','wind_error_zero','aiding_and_map']
 for row,case in enumerate(HEADS):
  for col,job in enumerate(jobs):
   ax=axes[row,col]
   for mid,g in pc[pc['case'].eq(case)&pc.job.eq(job)].groupby('mission'):
    g=g.sort_values('particles');ax.plot(g.particles,g.outbound_miss_m,'o-',ms=3,label=f'Check {mid-1999}')
   ax.set(xscale='log',xlabel='Particles',ylabel='Actual B miss (m)',title=NAMES[case]+' / '+job.replace('_',' '));ax.grid(alpha=.15)
 axes.flat[0].legend(fontsize=8)
 save(fig,'07_numerical_sensitivity','Four preselected missions outside the main evaluation set. Every particle count shown. Bootstrap bands on main curves do not include particle approximation or physical-model uncertainty.')
 old=pd.read_csv(P/'field_operation/results/all_missions.csv');baseline=a[a.job.eq('baseline')].sort_values(['mission','case']);old=old[old.speed.eq(25)&old.profile.eq('reference')&old['case'].isin(HEADS)].sort_values(['mission','case'])
 np.testing.assert_allclose(baseline.outbound_miss_m,old.outbound_miss_m,rtol=0,atol=1e-8,equal_nan=True)
 assert np.array_equal(baseline.outbound_arrived.to_numpy(),old.outbound_arrived.to_numpy())
 ext=pd.read_csv(R/'results/particle_checks_extended.csv');assert len(ext)==320;assert ext.mission.nunique()==20;assert (ext.groupby(['job','case','particles']).size()==20).all()
 meta=json.loads((R/'NUMERICAL_PLAN.json').read_text());assert hashlib.sha256((P/'destination_checks_extended.py').read_bytes()).hexdigest()==meta['source_sha256'];nr=[]
 for (job,case),g in ext.groupby(['job','case']):
  w=g.pivot(index='mission',columns='particles',values='outbound_miss_m');diff=np.abs(w[16384]-w[4096]);nr.append(dict(job=job,case=case,n=20,median_4096_m=q(w[4096],.5),median_16384_m=q(w[16384],.5),median_absolute_change_m=diff.median(),p90_absolute_change_m=q(diff,.9)))
 ns=pd.DataFrame(nr);ns.to_csv(R/'results/numerical_summary.csv',index=False)
 fig,axes=plt.subplots(1,2,figsize=(13,6));jobs=['baseline','map_error_zero','wind_error_zero','aiding_and_map'];xx=np.arange(4)
 for j,case in enumerate(HEADS):
  g=ns[ns['case'].eq(case)].set_index('job').loc[jobs];axes[j].bar(xx-.17,g.median_4096_m,.32,color='#95a6b0',label='4,096 particles');axes[j].bar(xx+.17,g.median_16384_m,.32,color=COL[j],label='16,384 particles');axes[j].set(xticks=xx,xticklabels=['Reference','Zero map\nresidual','Zero wind\nerror','Aiding + calmer\nwind + map'],ylabel='Median actual B miss (m)',title=NAMES[case]);axes[j].legend(fontsize=8)
 save(fig,'09_numerical_ensemble','20 paired numerical-check missions per bar, independent error draws at existing sites. Changing cloud size can change steering and true trajectory. Neither count is chosen for a favorable outcome.')
 calfiles=sorted((R/'results/calibrated').glob('mission_*.csv'));assert len(calfiles)==100
 cal=pd.concat([pd.read_csv(f) for f in calfiles],ignore_index=True);assert len(cal)==600;assert (cal.groupby(['job','case']).size()==100).all();assert not cal.duplicated(['mission','job','case']).any()
 for n,h in json.loads((R/'CALIBRATED_PLAN.json').read_text())['source_hashes'].items():assert hashlib.sha256((P/n).read_bytes()).hexdigest()==h
 cal.to_csv(R/'results/calibrated_runs.csv',index=False);cr=[]
 for (job,case),g in cal.groupby(['job','case']):
  v=g.sort_values('mission').outbound_miss_m.fillna(np.inf).to_numpy();boot=np.array([np.median(v[i]) for i in idx]);cr.append(dict(job=job,case=case,n=len(g),median_m=q(v,.5),p95_m=q(v,.95),within50=float((v<=50).mean()),within100=float((v<=100).mean()),arrivals=int(g.outbound_arrived.sum()),median_low=np.quantile(boot,.025),median_high=np.quantile(boot,.975)))
 cs=pd.DataFrame(cr);cs.to_csv(R/'results/calibrated_summary.csv',index=False)
 fig,axes=plt.subplots(1,2,figsize=(13,6));jobs=['calibrated_aiding','aiding_and_map','aiding_map_quiet_field'];xx=np.arange(3)
 for j,case in enumerate(HEADS):
  new=cs[cs['case'].eq(case)].set_index('job').loc[jobs];ax=axes[j]
  ax.bar(xx,new.median_m,.55,color=COL[j],label='Calibrated filter; original weather');ax.vlines(xx,new.median_low,new.median_high,color='#354e60',lw=1.5);ax.hlines(s[s['case'].eq(case)&s.job.eq('baseline')].median_m.iloc[0],-.5,2.5,color='#364d5c',ls=':',label='Reference mission median');ax.set(xticks=xx,xticklabels=['Aiding','Aiding + map','Aiding + map +\nquieter temporal field'],ylabel='Median actual B miss (m)',title=NAMES[case]);ax.legend(fontsize=8)
 save(fig,'08_calibration_settings','Original weather retained for every bar. Improved launch-wind calibration and matched uncertainty settings; dotted line is reference. Bands are 95% geographic bootstrap intervals. 100 missions per bar.')
 print('Updated calibration comparison:',cs.round(2).to_string(index=False),flush=True)
 report=dict(software_checks_passed=True,calibration_companion_runs=600,all_200_baseline_destinations_match_previous_study=True,numerical_check_runs=384,numerical_check_unique_missions=20,runs=len(a),missions=100,heads=2,jobs=len(ds.plan()),levels_per_factor=13,factors=9,geographic_blocks=blocks,bootstrap_replicates=len(idx),primary_metric='True waypoint B miss at first onboard estimated arrival',prior_filter='Fixed reference priors for all interventions',model_validated_by_flight=False)
 (R/'verification.json').write_text(json.dumps(report,indent=2));print(s[s.job.isin(packages)].round(2).to_string(index=False),flush=True)
 return s
if __name__=='__main__':analyze()
