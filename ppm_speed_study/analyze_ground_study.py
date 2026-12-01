"""Destination outcomes and observed error evolution, with censoring exposed."""
import os
os.environ.setdefault('MPLCONFIGDIR','/private/tmp/ppm_mpl');os.environ.setdefault('OPENBLAS_NUM_THREADS','1')
from pathlib import Path
import json,hashlib
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import ground_study as g
P=g.P;R=g.R;AIDS=g.AIDS;NAMES={'air':'Airspeed + estimated wind','ground_body':'Body ground velocity, 2%','ground_course_1pct':'Optimistic speed + course, 1%'};NAMES['ground_body_launchcal']='Body ground velocity + launch calibration';COL=['#c18428','#087f93','#7958a1','#4c9659'];HEADS=['Lite buffer','Toroid 1 Hz buffer'];HN={'Lite buffer':'PPM-Lite','Toroid 1 Hz buffer':'Toroid 1 Hz'}
plt.rcParams.update({'font.size':10,'axes.spines.top':False,'axes.spines.right':False})
def quant(v,p):
 a=np.sort(np.where(np.isfinite(v),v,np.inf));return float(np.median(a)) if p==.5 else float(a[int(np.ceil(p*len(a)))-1])
def save(fig,name,caption):
 fig.set_layout_engine('constrained',rect=(0,.065,1,.94));fig.text(.025,.012,caption,fontsize=8,color='#4c6371')
 for ext in ['png','pdf']:fig.savefig(R/'figures'/f'{name}.{ext}',dpi=180,bbox_inches='tight')
 plt.close(fig)
def bootindices():
 m=pd.read_csv(R/'routes.csv').set_index('mission');b={}
 for i,mid in enumerate(range(3000,3100)):b.setdefault(str(m.loc[mid,'cluster']),[]).append(i)
 keys=list(b);rng=np.random.default_rng(2026112801);return [np.concatenate([b[k] for k in rng.choice(keys,len(keys),replace=True)]) for _ in range(2000)]
def analyze():
 cfg=json.loads((R/'PLAN.json').read_text())
 for n,h in cfg['sources'].items():assert hashlib.sha256((P/n).read_bytes()).hexdigest()==h,n
 fs=list((R/'results').glob('site_*.csv'));assert len(fs)==100;a=pd.concat([pd.read_csv(f) for f in fs],ignore_index=True);assert len(a)==4000;assert not a.duplicated(['cohort','mission','length_km','aiding','case']).any();assert (a.groupby(['cohort','length_km','aiding','case']).size()==100).all();a.to_csv(R/'results/all_runs.csv',index=False)
 old=pd.read_csv(P/'destination_sensitivity/results/all_runs.csv');ref=old[old.job.eq('baseline')].sort_values(['mission','case']);new=a[a.cohort.eq('original')&a.aiding.eq('air')&a['case'].isin(HEADS)].sort_values(['mission','case']);np.testing.assert_allclose(new.outbound_miss_m,ref.outbound_miss_m,rtol=0,atol=1e-8,equal_nan=True)
 idx=bootindices();rows=[]
 for keys,z in a.groupby(['cohort','length_km','aiding','case']):
  z=z.sort_values('mission');v=z.outbound_miss_m.fillna(np.inf).to_numpy();med=np.array([np.median(v[i]) for i in idx]);s=v<=100;bs=np.array([s[i].mean() for i in idx]);valid=z.outbound_miss_m.dropna()
  rows.append(dict(cohort=keys[0],length_km=keys[1],aiding=keys[2],case=keys[3],n=len(z),arrivals=int(z.outbound_arrived.sum()),median_m=quant(v,.5),p90_m=quant(v,.9),p95_m=quant(v,.95),arrivals_only_p95_m=quant(valid,.95) if len(valid) else np.nan,median_low=quant(med,.025),median_high=quant(med,.975),within50=float((v<=50).mean()),within100=float(s.mean()),within200=float((v<=200).mean()),success_low=quant(bs,.025),success_high=quant(bs,.975),height_unsupported=int(z.status.eq('height_outside_map_model').sum()),left_map=int(z.status.eq('left_map').sum()),timeout=int(z.status.eq('timeout').sum()),support_loss=int(z.status.eq('no_supported_particles').sum()),sensor_endurance_exceeded=int(z.sensor_endurance_exceeded.sum()),median_readings=float(z.used.median()),median_acceptance=float((z.used/z.attempts.replace(0,np.nan)).median()),median_time_s=float(z.time_s.median()),median_flown_km=float(z.distance_km.median()),flight_median_error_m=float(z.nav_median_m.median()),coverage95=float(z.coverage.mean())))
 s=pd.DataFrame(rows);s.to_csv(R/'results/summary.csv',index=False)
 # Companion uses the same physical body sensor, conditioned only on an initial GNSS velocity observation.
 cf=list((R/'launch_calibration/results').glob('site_*.csv'));assert len(cf)==100;cal=pd.concat([pd.read_csv(f) for f in cf],ignore_index=True);assert len(cal)==800;assert not cal.duplicated(['cohort','mission','length_km','case']).any();cal.to_csv(R/'results/launch_calibration_runs.csv',index=False)
 for n,h in json.loads((R/'launch_calibration/PLAN.json').read_text())['sources'].items():assert hashlib.sha256((P/n).read_bytes()).hexdigest()==h
 cr=[]
 for keys,z in cal.groupby(['cohort','length_km','aiding','case']):
  v=z.sort_values('mission').outbound_miss_m.fillna(np.inf).to_numpy();b=np.array([np.median(v[i]) for i in idx]);bs=np.array([(v[i]<=100).mean() for i in idx]);cr.append(dict(cohort=keys[0],length_km=keys[1],aiding=keys[2],case=keys[3],n=len(z),arrivals=int(z.outbound_arrived.sum()),median_m=quant(v,.5),p95_m=quant(v,.95),arrivals_only_p95_m=quant(z.outbound_miss_m.dropna(),.95) if z.outbound_arrived.any() else np.nan,median_low=quant(b,.025),median_high=quant(b,.975),within50=float((v<=50).mean()),within100=float((v<=100).mean()),success_low=quant(bs,.025),success_high=quant(bs,.975),height_unsupported=int(z.status.eq('height_outside_map_model').sum()),left_map=int(z.status.eq('left_map').sum()),timeout=int(z.status.eq('timeout').sum()),support_loss=int(z.status.eq('no_supported_particles').sum()),sensor_endurance_exceeded=int(z.sensor_endurance_exceeded.sum()),median_time_s=z.time_s.median(),median_readings=z.used.median(),median_acceptance=float((z.used/z.attempts.replace(0,np.nan)).median())))
 cs=pd.DataFrame(cr);cs.to_csv(R/'results/launch_calibration_summary.csv',index=False)
 # Paired improvement intervals compare entire empirical medians, including failed arrivals.
 paired=[]
 for cohort in ['original','long']:
  for L in ([5] if cohort=='original' else [5,25,50]):
   for case in HEADS:
    both=pd.concat([a,cal],ignore_index=True);x=both[both.cohort.eq(cohort)&both.length_km.eq(L)&both['case'].eq(case)].pivot(index='mission',columns='aiding',values='outbound_miss_m').fillna(np.inf)
    for aid in AIDS[1:]+['ground_body_launchcal']:
     d=np.array([np.median(x['air'].to_numpy()[i])-np.median(x[aid].to_numpy()[i]) for i in idx]);paired.append(dict(cohort=cohort,length_km=L,case=case,aiding=aid,median_reduction_m=np.median(x.air)-np.median(x[aid]),low=quant(d,.025),high=quant(d,.975)))
 pd.DataFrame(paired).to_csv(R/'results/paired_improvements.csv',index=False)
 # Endpoint scores are distinct from time-along-flight accuracy.
 fig,axes=plt.subplots(1,2,figsize=(13,6))
 for j,case in enumerate(HEADS):
  for k,aid in enumerate(AIDS+['ground_body_launchcal']):
   data=pd.concat([s,cs],ignore_index=True);z=data[data.cohort.eq('long')&data['case'].eq(case)&data.aiding.eq(aid)].sort_values('length_km');axes[j].plot(z.length_km,z.median_m,'o-',c=COL[k],label=NAMES[aid]);axes[j].fill_between(z.length_km,z.median_low,z.median_high,color=COL[k],alpha=.12)
  axes[j].set(xlabel='Commanded A-to-B leg (km)',ylabel='Median actual B miss (m)',title=HN[case]);axes[j].legend(fontsize=8);axes[j].grid(alpha=.15)
 save(fig,'01_destination_by_length','100 paired missions per point, same site/direction within the long cohort. Bands: 95% geographic bootstrap intervals for the median. All failures retained.')
 fig,axes=plt.subplots(2,3,figsize=(16,9))
 for j,case in enumerate(HEADS):
  for col,L in enumerate([5,25,50]):
   for k,aid in enumerate(AIDS+['ground_body_launchcal']):
    data=pd.concat([a,cal],ignore_index=True);z=data[data.cohort.eq('long')&data.length_km.eq(L)&data['case'].eq(case)&data.aiding.eq(aid)];v=np.sort(z.outbound_miss_m.fillna(np.inf));axes[j,col].step(v,np.arange(1,101)/100,where='post',c=COL[k],label=NAMES[aid])
   axes[j,col].axvline(100,color='#526979',ls=':',lw=1);axes[j,col].set(xscale='log',xlabel='Actual B miss (m)',ylabel='Fraction of all missions',ylim=(0,1.02),title=HN[case]+f' / {L} km');axes[j,col].grid(alpha=.15)
 axes[0,0].legend(fontsize=8)
 save(fig,'02_destination_distributions','Missing arrivals stay in the 100-mission denominator. Curves can end below 100% because unsupported height or another failure has no finite arrival score.')
 fig,axes=plt.subplots(1,2,figsize=(13,6))
 for j,case in enumerate(HEADS):
  for k,aid in enumerate(AIDS+['ground_body_launchcal']):
   data=pd.concat([s,cs],ignore_index=True);z=data[data.cohort.eq('long')&data['case'].eq(case)&data.aiding.eq(aid)].sort_values('length_km');axes[j].plot(z.length_km,z.within100*100,'o-',c=COL[k],label=NAMES[aid]);axes[j].fill_between(z.length_km,z.success_low*100,z.success_high*100,color=COL[k],alpha=.12)
  axes[j].set(xlabel='Commanded leg (km)',ylabel='B within 100 m (% of all missions)',ylim=(0,105),title=HN[case]);axes[j].legend(fontsize=8);axes[j].grid(alpha=.15)
 save(fig,'03_destination_success','Observed success fractions, not guaranteed operational probabilities. Unsupported conditions and nonarrivals are included as failures for this score.')
 # Dense evolution from 50 km flights: one sample at each first actual kilometre crossing.
 chunks=[]
 for f in (R/'learning').glob('long_*_50_*_n4096.csv'):
  if f.stat().st_size<10:continue
  parts=f.stem.split('_');mid=int(parts[1]);z=pd.read_csv(f)
  if not len(z):continue
  for aid in AIDS:
   if f'_{aid}_' in f.name:z['aiding']=aid;break
  suffix=parts[-2];z['case']=HEADS[0] if suffix=='0' else HEADS[1] if suffix=='2' else suffix;z['mission']=mid;chunks.append(z)
 for f in (R/'launch_calibration/learning').glob('long_*_50_*_n4096.csv'):
  if f.stat().st_size<10:continue
  z=pd.read_csv(f)
  if not len(z):continue
  parts=f.stem.split('_');z['mission']=int(parts[1]);z['aiding']='ground_body_launchcal';z['case']=HEADS[0] if parts[-2]=='0' else HEADS[1];chunks.append(z)
 learn=pd.concat(chunks,ignore_index=True);learn.to_csv(R/'results/learning_samples.csv',index=False);lr=[]
 for keys,z in learn[learn['case'].isin(HEADS)].groupby(['aiding','case','distance_checkpoint_km']):
  lr.append(dict(aiding=keys[0],case=keys[1],distance_km=keys[2],n=z.mission.nunique(),median_m=z.error_m.median(),p10_m=z.error_m.quantile(.1),p90_m=z.error_m.quantile(.9),heading_error_deg=np.median(np.abs(z.heading_bias_deg-z.true_heading_bias_deg))))
 ls=pd.DataFrame(lr);ls.to_csv(R/'results/learning_summary.csv',index=False);fig,axes=plt.subplots(2,2,figsize=(13,9))
 for j,case in enumerate(HEADS):
  for k,aid in enumerate(AIDS+['ground_body_launchcal']):
   z=ls[ls['case'].eq(case)&ls.aiding.eq(aid)&ls.distance_km.lt(50)].sort_values('distance_km');axes[0,j].plot(z.distance_km,z.median_m,c=COL[k],label=NAMES[aid]);axes[0,j].fill_between(z.distance_km,z.p10_m,z.p90_m,color=COL[k],alpha=.12);axes[1,j].plot(z.distance_km,z.n,c=COL[k])
  axes[0,j].set(xlabel='First actual along-route distance crossing (km)',ylabel='Position-estimate error (m)',title=HN[case]);axes[0,j].legend(fontsize=8);axes[0,j].grid(alpha=.15);axes[1,j].set(xlabel='Along-route distance (km)',ylabel='Missions reaching this crossing / 100',ylim=(0,105));axes[1,j].grid(alpha=.15)
 save(fig,'04_error_evolution','50 km flights: 1–49 km measured crossings; arrival at 50 km is scored separately. Shading: 10th–90th percentiles among missions reaching each crossing; lower panels expose censoring. Not a terminal-miss guarantee.')
 fig,axes=plt.subplots(1,2,figsize=(13,6))
 for j,case in enumerate(HEADS):
  for k,aid in enumerate(AIDS+['ground_body_launchcal']):
   z=ls[ls['case'].eq(case)&ls.aiding.eq(aid)&ls.distance_km.lt(50)].sort_values('distance_km');axes[j].plot(z.distance_km,z.heading_error_deg,c=COL[k],label=NAMES[aid])
  axes[j].set(xlabel='Along-route distance (km)',ylabel='Median absolute direction-bias estimation error (degrees)',title=HN[case]);axes[j].legend(fontsize=8);axes[j].grid(alpha=.15)
 save(fig,'05_heading_learning','Body sensor retains compass bias and gyro drift; optimistic bridge measures course with its smaller 1% direction budget. Curves use crossings 1–49 km; the 50 km bin is omitted because arrival normally occurs just before it.')
 fig,axes=plt.subplots(1,2,figsize=(13,6))
 for j,case in enumerate(HEADS):
  for k,aid in enumerate(AIDS):
   z=s[s.cohort.eq('long')&s['case'].eq(case)&s.aiding.eq(aid)].sort_values('length_km');axes[j].plot(z.length_km,z.height_unsupported,'o-',c=COL[k],label=NAMES[aid])
  axes[j].set(xlabel='Commanded leg (km)',ylabel='Unsupported-height runs / 100',ylim=(0,100),title=HN[case]);axes[j].legend(fontsize=8)
 save(fig,'06_unsupported_height','Truth outside 0–40 m above the survey plane is a model-support limitation, not an aircraft crash. Arrival-only tail statistics are separate and must not replace the all-mission score.')
 fig,axes=plt.subplots(1,2,figsize=(13,6))
 for j,case in enumerate(HEADS):
  for k,aid in enumerate(AIDS):
   m=s[s.cohort.eq('long')&s['case'].eq(case)&s.aiding.eq(aid)].sort_values('length_km');dr=s[s.cohort.eq('long')&s['case'].eq('dr')&s.aiding.eq(aid)].sort_values('length_km');axes[j].plot(m.length_km,m.median_m,'o-',c=COL[k],label=NAMES[aid]+' + map');axes[j].plot(dr.length_km,dr.median_m,'x--',c=COL[k],alpha=.7,label=NAMES[aid]+' DR')
  axes[j].set(xlabel='Commanded leg (km)',ylabel='Median actual B miss (m)',yscale='log',title=HN[case]);axes[j].legend(fontsize=7);axes[j].grid(alpha=.15)
 save(fig,'07_dead_reckoning_controls','DR navigators receive the same aiding data model and steer their own aircraft, without magnetic corrections. They are not tracks scored along a truth-controlled route.')
 fig,axes=plt.subplots(1,2,figsize=(13,6))
 for j,case in enumerate(HEADS):
  for aid,label,color in [('ground_body','Factory prior','#95a5af'),('ground_body_launchcal','One pre-loss GNSS velocity','#087f93')]:
   z=(s if aid=='ground_body' else cs);z=z[z.cohort.eq('long')&z['case'].eq(case)&z.aiding.eq(aid)].sort_values('length_km');axes[j].plot(z.length_km,z.median_m,'o-',c=color,label=label);axes[j].fill_between(z.length_km,z.median_low,z.median_high,color=color,alpha=.12)
  axes[j].set(xlabel='Commanded leg (km)',ylabel='Median B miss (m)',title=HN[case]);axes[j].legend(fontsize=8);axes[j].grid(alpha=.15)
 save(fig,'08_launch_velocity_calibration','Identical physical ground sensor and weather. Prior conditioning uses one noisy observed pre-loss GNSS velocity, not a true bias or future fixes. 100 missions per point.')
 nf=list((R/'numerical/results').glob('mission_*.csv'));assert len(nf)==8;num=pd.concat([pd.read_csv(f) for f in nf],ignore_index=True);assert len(num)==256;num.to_csv(R/'results/numerical_runs.csv',index=False)
 for n,h in json.loads((R/'numerical/PLAN.json').read_text())['sources'].items():assert hashlib.sha256((P/n).read_bytes()).hexdigest()==h
 nr=[]
 for keys,z in num.groupby(['length_km','aiding','case']):
  w=z.pivot(index='mission',columns='particles',values='outbound_miss_m');v=np.abs(w[4096]-w[16384]);nr.append(dict(length_km=keys[0],aiding=keys[1],case=keys[2],median_4096_m=quant(w[4096],.5),median_16384_m=quant(w[16384],.5),median_abs_change_m=v.median(),paired_finite=int(v.notna().sum())))
 ns=pd.DataFrame(nr);ns.to_csv(R/'results/numerical_summary.csv',index=False)
 fig,axes=plt.subplots(2,2,figsize=(14,9));na=AIDS+['ground_body_launchcal'];xx=np.arange(4)
 for j,case in enumerate(HEADS):
  for row,L in enumerate([5,50]):
   z=ns[ns['case'].eq(case)&ns.length_km.eq(L)].set_index('aiding').loc[na];ax=axes[row,j];ax.bar(xx-.17,np.where(np.isfinite(z.median_4096_m),z.median_4096_m,np.nan),.32,color='#95a5af',label='4,096 particles');ax.bar(xx+.17,np.where(np.isfinite(z.median_16384_m),z.median_16384_m,np.nan),.32,color='#087f93',label='16,384 particles');ax.set(xticks=xx,xticklabels=['Air','Body ground','1% bridge','Launch-cal ground'],ylabel='Median B miss (m)',title=HN[case]+f' / {L} km');ax.legend(fontsize=8)
 save(fig,'09_particle_checks','Eight separate error-seed missions at existing sites. Both particle counts retained. Nonarrival scores are unbounded; numerical movement limits interpretation of small performance differences.')
 zf=list((R/'z_control/results').glob('site_*.csv'));assert len(zf)==100;zz=pd.concat([pd.read_csv(f) for f in zf],ignore_index=True);assert len(zz)==600;assert (zz.groupby(['aiding','case']).size()==100).all();zz.to_csv(R/'results/z_control_runs.csv',index=False)
 for n,h in json.loads((R/'z_control/PLAN.json').read_text())['sources'].items():assert hashlib.sha256((P/n).read_bytes()).hexdigest()==h
 zr=[]
 for keys,z in zz.groupby(['aiding','case']):
  v=z.sort_values('mission').outbound_miss_m.fillna(np.inf).to_numpy();boot=np.array([np.median(v[i]) for i in idx]);zr.append(dict(aiding=keys[0],case=keys[1],n=len(z),arrivals=int(z.outbound_arrived.sum()),median_m=quant(v,.5),p95_m=quant(v,.95),arrivals_only_p95_m=quant(z.outbound_miss_m.dropna(),.95) if z.outbound_arrived.any() else np.nan,median_low=quant(boot,.025),median_high=quant(boot,.975),within100=float((v<=100).mean()),height_unsupported=int(z.status.eq('height_outside_map_model').sum()),left_map=int(z.status.eq('left_map').sum()),timeout=int(z.status.eq('timeout').sum()),median_time_s=z.time_s.median(),flight_median_error_m=z.nav_median_m.median()))
 assert json.loads((R/'z_control/dense_geometry_check.json').read_text())['all_100_routes_and_offsets_supported']
 zs=pd.DataFrame(zr);zs.to_csv(R/'results/z_control_summary.csv',index=False)
 oracle=zz[zz['case'].eq('truth')&zz.outbound_arrived];assert oracle.outbound_miss_m.le(20+1e-6).all()
 fig,axes=plt.subplots(1,2,figsize=(13,6));data=pd.concat([a,cal],ignore_index=True)
 for j,case in enumerate(HEADS):
  for aid,color in [('ground_body','#087f93'),('ground_body_launchcal','#4c9659')]:
   st=data[data.cohort.eq('long')&data.length_km.eq(50)&data['case'].eq(case)&data.aiding.eq(aid)];zt=zz[zz['case'].eq(case)&zz.aiding.eq(aid)]
   for frame,ls,label in [(st,'--','Straight'),(zt,'-', 'Z route')]:
    axes[j].step(np.sort(frame.outbound_miss_m.fillna(np.inf)),np.arange(1,101)/100,where='post',c=color,ls=ls,label=label+' / '+('factory prior' if aid=='ground_body' else 'launch calibrated'))
  axes[j].axvline(100,c='black',ls=':',lw=1);axes[j].set(xscale='log',xlabel='Actual B miss (m)',ylabel='Fraction of all 100 missions',ylim=(0,1.02),title=HN[case]);axes[j].legend(fontsize=8);axes[j].grid(alpha=.15)
 save(fig,'10_z_route_control','50 km planned path length in both shapes. Z uses two 90-degree turns, 300 m radius; its endpoint displacement is about 36 km. Same starts/field/weather seeds, coverage-only heading/sign choices. This is not a turns-only causal test.')
 print('Z CONTROL',zs.round(2).to_string(index=False),flush=True)
 hf=list((R/'high_count/results').glob('mission_*.csv'));assert len(hf)==8;high=pd.concat([pd.read_csv(f) for f in hf],ignore_index=True);assert len(high)==64;high.to_csv(R/'results/high_count_runs.csv',index=False)
 for n,h in json.loads((R/'high_count/PLAN.json').read_text())['sources'].items():assert hashlib.sha256((P/n).read_bytes()).hexdigest()==h
 combined=pd.concat([num[num.length_km.eq(50)&num.aiding.isin(['ground_body','ground_body_launchcal'])],high],ignore_index=True);hr=[]
 for keys,z in combined.groupby(['aiding','case','particles']):
  hr.append(dict(aiding=keys[0],case=keys[1],particles=keys[2],n=len(z),median_m=quant(z.outbound_miss_m,.5),arrivals=int(z.outbound_arrived.sum())))
 hs=pd.DataFrame(hr);hs.to_csv(R/'results/high_count_summary.csv',index=False)
 diff=[]
 for keys,z in combined.groupby(['aiding','case']):
  w=z.pivot(index='mission',columns='particles',values='outbound_miss_m')
  for n0,n1 in [(4096,16384),(16384,32768),(32768,65536)]:
   dd=(w[n1]-w[n0]).abs();diff.append(dict(aiding=keys[0],case=keys[1],from_particles=n0,to_particles=n1,paired_finite=int(dd.notna().sum()),median_abs_change_m=dd.median(),max_abs_change_m=dd.max()))
 pd.DataFrame(diff).to_csv(R/'results/high_count_changes.csv',index=False)
 fig,axes=plt.subplots(2,2,figsize=(13,9))
 for j,case in enumerate(HEADS):
  for row,aid in enumerate(['ground_body','ground_body_launchcal']):
   ax=axes[row,j];z=combined[combined['case'].eq(case)&combined.aiding.eq(aid)]
   for mid,t in z.groupby('mission'):
    t=t.sort_values('particles');ax.plot(t.particles,t.outbound_miss_m,'o-',ms=3,alpha=.6,label=f'Check {mid-3999}')
   t=hs[hs['case'].eq(case)&hs.aiding.eq(aid)].sort_values('particles');ax.plot(t.particles,t.median_m,'ks--',lw=2,label='All-eight median');ax.set(xscale='log',yscale='log',xlabel='Particles',ylabel='Actual B miss (m)',title=HN[case]+' / '+('factory prior' if aid=='ground_body' else 'launch conditioned'));ax.grid(alpha=.15)
 axes[0,0].legend(fontsize=7,ncol=2)
 save(fig,'11_high_count_audit','50 km diagnostics after material 4k/16k sensitivity. All 4,096/16,384/32,768/65,536 counts retained; eight independent error seeds at existing sites. Main 4k long-flight numbers are exploratory, not validated hardware accuracy.')
 print('HIGH COUNT AUDIT',hs.round(2).to_string(index=False),flush=True)
 checks=dict(long_body_ground_particle_convergence_established=False,long_flight_outputs_exploratory=True,all_4000_rows_checked=True,z_control_runs=600,launch_calibration_runs=800,numerical_check_runs=320,higher_count_checks=64,all_200_original_air_destinations_exact=True,ground_vector_rotation_checked=True,map_only_route_selection=True,main_particles=4096,flight_validated=False,actual_ground_velocity_sensor_specified=False)
 (R/'verification.json').write_text(json.dumps(checks,indent=2));print(s[s['case'].isin(HEADS)].round(2).to_string(index=False),flush=True);print('LAUNCH CALIBRATION',cs.round(2).to_string(index=False),flush=True)
 return s
if __name__=='__main__':analyze()
