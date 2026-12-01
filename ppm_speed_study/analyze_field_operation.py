"""Mission-level field-use results, preserving nonarrivals in denominators."""
import os
os.environ.setdefault('MPLCONFIGDIR','/private/tmp/ppm_mpl')
from pathlib import Path
import json,hashlib
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from field_operation import R,P,load,scenario
CASES=['Lite buffer','Toroid 0.5 Hz buffer','Toroid 1 Hz buffer','Toroid 2 Hz buffer','dr','truth'];LABEL=['PPM-Lite','Toroid 0.5 Hz','Toroid 1 Hz','Toroid 2 Hz','Dead reckoning','Oracle'];COL=['#c17d24','#b34d74','#087f93','#5864af','#89949c','#273f55'];NAMES=dict(zip(CASES,LABEL))
plt.rcParams.update({'font.size':10,'axes.spines.top':False,'axes.spines.right':False})
def save(fig,name,caption):
 fig.set_layout_engine('constrained',rect=(0,.07,1,.94));fig.text(.035,.012,caption,fontsize=8,color='#52616b')
 for ext in ['png','pdf']:fig.savefig(R/'figures'/f'{name}.{ext}',dpi=160,bbox_inches='tight')
 plt.close(fig)
def inclusive(v,p):
 a=np.sort(np.where(np.isfinite(v),v,np.inf));return float(np.median(a)) if p==.5 else float(a[int(np.ceil(p*len(a)))-1])
def analyze():
 files=sorted((R/'results').glob('mission_*.csv'));assert len(files)==100
 a=pd.concat([pd.read_csv(p) for p in files],ignore_index=True);assert len(a)==2400
 assert (a.groupby(['case','speed','profile']).size()==100).all();assert not a.duplicated(['mission','case','speed','profile']).any()
 a.to_csv(R/'results/all_missions.csv',index=False);rows=[]
 for keys,g in a.groupby(['case','speed','profile']):
  row=dict(case=keys[0],speed=keys[1],profile=keys[2],n=len(g),declared_complete=int(g.home_arrived.sum()),out_median_m=inclusive(g.outbound_miss_m,.5),out_p95_m=inclusive(g.outbound_miss_m,.95),home_median_m=inclusive(g.home_miss_m,.5),home_p95_m=inclusive(g.home_miss_m,.95),flight_error_median_m=float(g.nav_median_m.median()),typical_flight_p95_m=float(g.nav_p95_m.median()),across_flights_p95_m=float(g.nav_p95_m.quantile(.95)),time_within100=float(g.within100.mean()),coverage95=float(g.coverage.mean()),joint_within100=float((g.outbound_arrived&g.home_arrived&g.outbound_miss_m.le(100)&g.home_miss_m.le(100)).mean()),joint_within200=float((g.outbound_arrived&g.home_arrived&g.outbound_miss_m.le(200)&g.home_miss_m.le(200)).mean()),elapsed_s=float(g.time_s.median()),distance_km=float(g.distance_km.median()),median_readings=float(g.used.median()),median_acceptance=float((g.used/g.attempts.replace(0,np.nan)).median()),height_unsupported=int(g.status.eq('height_outside_map_model').sum()),left_map=int(g.status.eq('left_map').sum()),timeout=int(g.status.eq('timeout').sum()),particle_support_loss=int(g.status.eq('no_supported_particles').sum()))
  rows.append(row)
 summary=pd.DataFrame(rows);summary.to_csv(R/'results/summary.csv',index=False)
 # Paired mission bootstrap, clustered by the previously fixed 30 km geographic blocks.
 manifest=pd.read_csv(P/'realistic_navigation/results/route_manifest.csv').set_index('route');rng=np.random.default_rng(2026112902);cis=[]
 for speed,profile in [(15.,'reference'),(25.,'reference'),(60.,'reference'),(25.,'stress')]:
  g=a[a.speed.eq(speed)&a.profile.eq(profile)];wide=g.pivot(index='mission',columns='case',values='nav_median_m');diff=wide['Lite buffer']-wide['Toroid 1 Hz buffer'];blocks={}
  for mid,val in diff.items():blocks.setdefault(str(manifest.loc[20+mid%100,'cluster']),[]).append(val)
  keys=list(blocks);vals=[]
  for _ in range(2000):vals.append(np.median(np.concatenate([blocks[k] for k in rng.choice(keys,len(keys),replace=True)])))
  cis.append(dict(speed=speed,profile=profile,median_lite_minus_toroid_m=float(np.median(diff)),low=float(np.quantile(vals,.025)),high=float(np.quantile(vals,.975)),clusters=len(keys)))
 pd.DataFrame(cis).to_csv(R/'results/paired_intervals.csv',index=False)
 d=load();ctx=scenario(d,1000,25.,'reference');fig,axes=plt.subplots(1,3,figsize=(15,6));x0,y0=ctx['gps'];span=5.5;bounds=(x0-span,x0+span,y0-span,y0+span);i0,i1=int(bounds[2]/.0375),int(bounds[3]/.0375)+1;j0,j1=int(bounds[0]/.0375),int(bounds[1]/.0375)+1
 for ax,case,ci in zip(axes,['dr','Lite buffer','Toroid 1 Hz buffer'],['dr',0,2]):
  f=pd.read_csv(R/'results'/f'trace_1000_25_reference_{ci}_n4096.csv');ax.imshow(d['z20'][i0:i1,j0:j1],origin='lower',extent=[j0*.0375-x0,j1*.0375-x0,i0*.0375-y0,i1*.0375-y0],cmap='RdBu_r',vmin=-350,vmax=350,alpha=.6)
  plan=np.vstack([ctx['out'],ctx['back'][1:]]);ax.plot(plan[:,0]-x0,plan[:,1]-y0,'k--',lw=1,label='Plan');ax.plot(f.true_x_km-x0,f.true_y_km-y0,c='#263c4d',lw=2,label='Actual flight');ax.plot(f.est_x_km-x0,f.est_y_km-y0,c=COL[CASES.index(case)],lw=1,label='Estimate');ax.scatter([0,ctx['B'][0]-x0],[0,ctx['B'][1]-y0],marker='o',s=25,c='black');ax.set(xlabel='East from planned home (km)',ylabel='North (km)',title=NAMES[case],aspect='equal');ax.legend(fontsize=8)
 save(fig,'01_closed_loop_paths','Simulation: first evaluation mission, fixed by ID. Each aircraft steers using its own estimate, so its true path and observations differ. Same plan, wind and fixed spatial field.')
 fig,axes=plt.subplots(2,2,figsize=(12,9))
 for col,profile in enumerate(['reference','stress']):
  for i,case in enumerate(CASES[:5]):
   g=a[a.case.eq(case)&a.speed.eq(25)&a.profile.eq(profile)];axes[0,col].step(np.sort(g.nav_median_m),np.arange(1,101)/100,where='post',c=COL[i],label=NAMES[case]);home=np.sort(g.home_miss_m.fillna(np.inf));axes[1,col].step(home,np.arange(1,101)/100,where='post',c=COL[i])
  axes[0,col].set(xscale='log',xlabel='Per-flight median navigation error (m)',ylabel='Fraction of missions',title=f'{profile.capitalize()} / 25 m/s');axes[0,col].legend(fontsize=8);axes[1,col].set(xscale='log',xlabel='True home miss when arrival is declared (m)',ylabel='Fraction of all missions');axes[1,col].axvline(100,c='black',ls=':',lw=.8)
 save(fig,'02_error_distributions','100 missions per curve. Failed/nonarriving missions remain in the home-error denominator; their error is unbounded for percentile scoring. Position error and goal miss are different metrics.')
 fig,axes=plt.subplots(1,2,figsize=(12,5))
 for i,case in enumerate(CASES[:5]):
  g=summary[summary.case.eq(case)&summary.profile.eq('reference')].sort_values('speed');axes[0].plot(g.speed,g.flight_error_median_m,'o-',c=COL[i],label=NAMES[case]);axes[1].plot(g.speed,g.joint_within100*100,'o-',c=COL[i])
 axes[0].set(xlabel='Commanded airspeed (m/s)',ylabel='Median of per-flight median error (m)',yscale='log',title='Navigation during flight');axes[0].legend(fontsize=8);axes[1].set(xlabel='Commanded airspeed (m/s)',ylabel='Both goals within 100 m (%)',ylim=(0,105),title='Actual mission outcome')
 save(fig,'03_speed_and_success','Reference aiding profile; 100 missions at each speed. GNSS is available only at the initial cruise state. Different instruments can take different times and paths to declare arrival.')
 fig,axes=plt.subplots(2,2,figsize=(12,8))
 for col,ci in enumerate([0,2]):
  f=pd.read_csv(R/'results'/f'trace_1000_25_reference_{ci}_n4096.csv');ax=axes[0,col];ax.plot(f.time_s,f.error_m,label='Actual position error',c=COL[ci]);ax.plot(f.time_s,f.r95_m,'--',c='#586e7a',label='Reported 95% radius');ax.set(xlabel='Elapsed time (s)',ylabel='Metres',title=NAMES[CASES[ci]],yscale='log');ax.legend(fontsize=8);ax2=ax.twiny();ax2.set_xlim(ax.get_xlim());ticks=np.linspace(0,f.time_s.max(),5);ax2.set_xticks(ticks,labels=[str(int(np.interp(t,f.time_s,f.used))) for t in ticks]);ax2.set_xlabel('Good readings received')
  ax=axes[1,col];ax.plot(f.time_s,f.wind_e_ms,c='#087f93',label='Estimated east wind');ax.plot(f.time_s,np.interp(f.time_s,ctx['t'],ctx['wind'][:,0]),'--',c='#087f93',alpha=.6,label='True east wind');ax.plot(f.time_s,f.wind_n_ms,c='#b34d74',label='Estimated north wind');ax.plot(f.time_s,np.interp(f.time_s,ctx['t'],ctx['wind'][:,1]),'--',c='#b34d74',alpha=.6,label='True north wind');ax.set(xlabel='Elapsed time (s)',ylabel='Wind (m/s)');ax.legend(fontsize=7)
 save(fig,'04_error_and_wind','First evaluation mission at 25 m/s. True wind is plotted only for evaluation; the navigator receives no true wind after the initial GNSS-derived estimate. Radius is model uncertainty, not validated accuracy.')
 fig,axes=plt.subplots(1,2,figsize=(12,5))
 for col,profile in enumerate(['reference','stress']):
  g=summary[summary.speed.eq(25)&summary.profile.eq(profile)].set_index('case').loc[CASES[:4]];axes[col].bar(np.arange(4),g.coverage95*100,color=COL[:4]);axes[col].axhline(95,c='black',ls=':',lw=1);axes[col].set(xticks=np.arange(4),xticklabels=['Lite','.5 Hz','1 Hz','2 Hz'],ylim=(0,105),ylabel='Truth inside reported 95% radius (%)',title=profile.capitalize())
 save(fig,'05_uncertainty_coverage','Coverage is evaluated at the same 1 Hz navigation epochs for every instrument. A nominal 95% label is meaningful only if empirical coverage supports it. All missions retained.')
 counts=pd.read_csv(R/'results/particle_checks.csv');fig,axes=plt.subplots(1,2,figsize=(12,5))
 for col,case in enumerate([CASES[0],CASES[2]]):
  for mid in range(2000,2004):
   g=counts[counts.case.eq(case)&counts.mission.eq(mid)].sort_values('particles');axes[col].plot(g.particles,g.nav_median_m,'o-',label=f'Check {mid-1999}')
  axes[col].set(xscale='log',xlabel='Particles',ylabel='Per-flight median position error (m)',title=NAMES[case]);axes[col].legend(fontsize=8)
 save(fig,'06_particle_sensitivity','Four preselected numerical-check missions, distinct from the 100 evaluation missions. All counts shown. No successful cloud size is selected after observing outcomes.')
 print(summary[summary.speed.eq(25)].round(2).to_string(index=False))
 return summary
if __name__=='__main__':analyze()
