"""Closed-loop operational scenario. Navigation never receives simulator truth."""
import os
os.environ.setdefault('OPENBLAS_NUM_THREADS','1');os.environ.setdefault('OMP_NUM_THREADS','1')
from pathlib import Path
import argparse,json,time,hashlib
import numpy as np
import pandas as pd
from numba import njit
import stress as q
import ppm_waveform as wf
import field_kernel as fk
from continuous_extras import upward,window_stats
from scipy.linalg import eigh
from fl.truth import PlaneWaves
from fl.gsi_sim import GSISpectra,Leveling
P=Path(__file__).resolve().parent;R=P/'field_operation';DT=.1;G=9.80665

def ou(rng,n,sd,tau):
 a=np.exp(-DT/tau);v=np.empty(n);v[0]=rng.normal(0,sd)
 for i in range(1,n):v[i]=a*v[i-1]+rng.normal(0,sd*np.sqrt(1-a*a))
 return v

def wrap(x):return (x+np.pi)%(2*np.pi)-np.pi

@njit(cache=True)
def field(z0,z20,z40,fmap,x,y,h,wave,level,amp,levamp,scale):
 base=fk.at_height(z0,z20,z40,x,y,h);u=0.;lev=0.
 for k in range(wave.shape[0]):u+=np.cos(x*wave[k,0]+y*wave[k,1]+wave[k,2])*np.exp(-wave[k,3]*h*.001)
 for k in range(level.shape[0]):lev+=np.cos(x*level[k,0]+y*level[k,1]+level[k,2])
 f=fk.point(fmap,x,y)
 return base+scale*amp*u*f+levamp*lev

def load():
 d=q.load_data();d['z20']=np.load(P/'realistic_navigation/z_above_20.npy',mmap_mode='r');f=R/'z_above_40.npy'
 if not f.exists():np.save(f,upward(d['z'],40))
 d['z40']=np.load(f,mmap_mode='r');d['manifest']=pd.read_csv(P/'realistic_navigation/results/route_manifest.csv');return d

def scenario(d,mid,speed,profile):
 # Time-only random sources are shared across navigators and instruments.
 row=d['manifest'].set_index('route').loc[20+mid%100];phi=float(row.theta);u=np.array([np.cos(phi),np.sin(phi)]);side=np.array([-u[1],u[0]])
 A=np.array([row.center_x_km,row.center_y_km])-2.5*u;rng=np.random.default_rng([20261129,mid,1]);gps=A+rng.normal(0,.005,2);B=gps+5*u
 back=np.array([B,gps]) if mid%2==0 else np.array([B,gps+2.5*u+1.5*side,gps]);out=np.array([gps,B]);length=5+np.linalg.norm(np.diff(back,axis=0),axis=1).sum();budget=2.5*length*1000/speed+120;n=24002;t=np.arange(n)*DT
 r=np.random.default_rng([20261129,mid,2]);theta=r.uniform(0,2*np.pi);steady=r.uniform(0,8)*np.array([np.cos(theta),np.sin(theta)]);slow=np.column_stack([ou(r,n,1,600),ou(r,n,1,600)]);gust=np.column_stack([ou(r,n,.5,5),ou(r,n,.5,5)]);wind=steady+slow+gust
 r=np.random.default_rng([20261129,mid,3]);scale=r.normal(0,.02);drift=r.normal(0,np.radians(10 if profile=='reference' else 100)/3600);hb=r.normal(0,np.radians(2))+drift*t+np.cumsum(r.normal(0,np.radians(.35)/60*np.sqrt(DT),n));va=speed*(1+scale)+ou(r,n,.5,1);hnoise=r.normal(0,np.radians(.2),n)
 barobias=ou(r,n,5,600);height=20-barobias+ou(r,n,3,30);baro=height+barobias+r.normal(0,.2,n)
 heading=np.arctan2(u[0],u[1]);air0=va[0]*np.array([np.sin(heading+hb[0]+hnoise[0]),np.cos(heading+hb[0]+hnoise[0])])*.001
 gpsvel=speed*u+wind[0]+r.normal(0,.2,2);windlaunch=(gpsvel-air0*1000+r.normal(0,1.5,2))*.001
 r=np.random.default_rng([20261129,mid,4]);diurnal=ou(r,n,5 if profile=='reference' else 20,1800 if profile=='reference' else 600)+r.normal(0,10)*t/3600;constant=r.normal(0,100)
 sp=GSISpectra(json.load(open(q.s.OLD/'results/gsi/gsi_info.json')));pw=PlaneWaves(np.random.default_rng([20261129,mid,5]),lambda k:sp.P_sub(k,.08),M=512,kmax=400);lev=Leveling(np.random.default_rng([20261129,mid,6]),M=256)
 wave=np.column_stack([pw.kx,pw.ky,pw.ph,pw.k]);level=np.column_stack([lev.kx,lev.ky,lev.ph]);gyro_noise=np.random.default_rng([20261129,mid,7]).normal(0,.1,(n,2))
 return dict(A=A,gps=gps,B=B,out=out,back=back,budget=budget,t=t,wind=wind,windlaunch=windlaunch,air0=air0,va=va,hb=hb,hnoise=hnoise,height=height,baro=baro,diurnal=diurnal,constant=constant,wave=wave,level=level,amp=.4473538267827184*pw.amp,levamp=lev.amp,fieldscale=1 if profile=='reference' else 2,heading=heading,inclination=np.radians(30+np.random.default_rng([20261129,mid,8]).normal(0,2)),gyro_noise=gyro_noise,mid=mid,speed=speed,profile=profile)

def projection(qp,a,b):
 v=b-a;f=np.clip(np.dot(qp-a,v)/max(np.dot(v,v),1e-12),0,1);return np.linalg.norm(qp-(a+f*v)),f

def guide(plan,index,p,lookahead):
 while index<len(plan)-2:
  v=plan[index+1]-plan[index];frac=np.dot(p-plan[index],v)/max(np.dot(v,v),1e-12)
  if frac>=1 or np.linalg.norm(p-plan[index+1])<max(.03,lookahead*.3):index+=1
  else:break
 _,f=projection(p,plan[index],plan[index+1]);target=plan[index]+f*(plan[index+1]-plan[index]);remaining=lookahead
 for j in range(index,len(plan)-1):
  end=plan[j+1];dist=np.linalg.norm(end-target)
  if dist>=remaining:target=target+(end-target)*remaining/max(dist,1e-12);break
  remaining-=dist;target=end.copy()
 return np.arctan2(target[0]-p[0],target[1]-p[1]),index


def window_quadrature(ci):
 record=q.CASES[ci][3];t=np.linspace(0,record,4097);a=np.exp(-2*t/wf.T2[ci]);mu=np.trapezoid(t*a,t)/np.trapezoid(a,t);den=np.trapezoid(a*(t-mu)**2,t);v=a*(t-mu);cu=np.r_[0,np.cumsum((v[1:]+v[:-1])*.5*np.diff(t))];K=np.maximum((cu[-1]-cu)/den,0);K/=np.trapezoid(K,t);u=(t-record/2)/record;m=np.array([np.trapezoid(K*u**j,t) for j in range(6)]);H0=np.array([[m[i+j] for j in range(3)] for i in range(3)]);H1=np.array([[m[i+j+1] for j in range(3)] for i in range(3)]);nodes=eigh(H1,H0,eigvals_only=True);weights=np.linalg.solve(np.vstack([nodes**j for j in range(3)]),m[:3]);assert (weights>0).all() and (abs(nodes)<.5).all();return nodes*record,weights

def waveform(ctx,ci,read_no,indices,hist,cal,tune):
 record=q.CASES[ci][3];end=indices[-1]*DT;start=end-record;sample=(np.arange(int(np.ceil(record*wf.FS)))+.5)/wf.FS;sample=sample[sample<record];times=start+sample;ht=np.arange(indices[-1]+1)*DT
 values=np.interp(times,ht,hist['field']);rot=np.interp(times,ht,hist['rotation']);amplitude=np.interp(times,ht,hist['amplitude'])
 # Residual rotation after a gyro-based correction is part of the sensor input, not a truth correction in navigation.
 phase=2*np.pi*wf.GAMMA*np.r_[0,np.cumsum(((values+rot)[1:]+(values+rot)[:-1])*.5/wf.FS)]-2*np.pi*wf.GAMMA*tune*sample
 rng=np.random.default_rng([20261129,ctx['mid'],int(ctx['speed']),ci,read_no,91]);jitter=rng.normal(0,cal.extra_frequency_jitter_nt);phase+=2*np.pi*wf.GAMMA*jitter*sample
 clock=ctx['clock'];phase+=2*np.pi*wf.GAMMA*clock*sample
 half=850 if ci==0 else 4500;in_band=np.abs(values+rot+clock-tune)<=half
 env=(1-np.exp(-q.CASES[ci][2]/wf.T1[ci]))*np.exp(-sample/wf.T2[ci]);sig=amplitude*in_band*env*np.exp(1j*(phase+rng.uniform(-np.pi,np.pi)))+(rng.normal(size=len(sample))+1j*rng.normal(size=len(sample)))*cal.noise_complex_rms/np.sqrt(2)
 half=850 if ci==0 else 4500;value,quality=wf.estimate(sig[None,:],sample,wf.T2[ci],half);v=float(value[0]);quality=float(quality[0]);neff=float(np.sum(env**2)**2/np.sum(env**4));coherent_snr=quality*np.sqrt(neff/max(1e-8,1-quality**2));good=coherent_snr>=5 and abs(v)<half*.99
 if ctx['profile']=='stress' and rng.random()<.3:good=False
 if ctx['profile']=='stress' and rng.random()<.1:v+=rng.standard_t(3)*100
 return v+tune,good,quality

def fly(d,ctx,ci,N=4096,mode='magnetic',dense=False):
 speed=ctx['speed'];mid=ctx['mid'];seed=710000+mid*100+int(speed);t=ctx['t'];true=ctx['A'].copy();psi=ctx['heading'];bank=0.;est=ctx['gps'].copy();wind_est=ctx['windlaunch'].copy();S,w=fk.initialize(est,wind_est,N,seed,np.radians(10)/3600,ctx['air0']) if mode=='magnetic' else (None,None)
 r95=.01224;p200=1.;mean=np.zeros(10);mean[:2]=est;mean[5:7]=wind_est;airprefix=[np.zeros(2)];last_air=np.zeros(2);last_pf=0.;plan=ctx['out'];index=0;leg='out';arriveB=None;arriveA=None;status='timeout';rows=[];readings=[];used=0;attempt=0;distance=0.;nis=np.nan
 hist={k:[] for k in ['field','rotation','amplitude','baro']};period,pol,record=q.CASES[ci][1:4];cycle=int(round(period/DT));first=int(round((pol+record)/DT));overhead=period-pol-record
 # Place record at the end of the acquisition portion, preserving Lite's 0.6 s processing delay.
 step_record_end=cycle-int(round(overhead/DT));pending=None;read_no=0
 cal=pd.read_csv(P/'realistic_navigation/results/waveform_calibration.csv').iloc[ci]
 tune_step=1700 if ci==0 else 9000;launch_map=fk.at_height(d['z'],d['z20'],d['z40'],est[0],est[1],ctx['baro'][0]);tune=float(np.round(launch_map/tune_step)*tune_step)
 ctx={**ctx,'clock':np.random.default_rng([20261129,mid,ci,93]).normal(0,1 if ci==0 else .0215)}
 qoffs,quad=window_quadrature(ci);all_errors=[];all_r95=[];all_xt=[];coverage_checks=[];bank_prev=0.;mc=1.;ms=0.
 if mode=='magnetic':mean,r95,p200,ess,mc,ms=fk.estimate(S,w);est=mean[:2].copy();wind_est=mean[5:7]+mean[7:9]
 for k,now in enumerate(t):
  if now>ctx['budget']+1e-9:break
  hm=psi+ctx['hb'][k]+ctx['hnoise'][k];airvel=ctx['va'][k]*np.array([np.sin(hm),np.cos(hm)])*.001
  if k:
   airprefix.append(airprefix[-1]+airvel*DT);air=np.array(airprefix[-1]);delta=air-last_air;dt=now-last_pf
   # Estimate between filter epochs uses only current/past aiding, never a later magnetic update.
   est=mean[:2]+np.array([delta[0]*mc-delta[1]*ms,delta[0]*ms+delta[1]*mc])+(mean[5:7]+mean[7:9])*dt
   if mode=='truth':est=true.copy()
  else:air=np.zeros(2)
  is_end=k>=step_record_end and (k-step_record_end)%cycle==0
  is_avail=k>0 and k%cycle==0
  if ctx['height'][k]<0 or ctx['height'][k]>40:status='height_outside_map_model';break
  rawfield=field(d['z'],d['z20'],d['z40'],d['fmap'],true[0],true[1],ctx['height'][k],ctx['wave'],ctx['level'],ctx['amp'],ctx['levamp'],ctx['fieldscale']) if mode=='magnetic' else fk.point(d['z'],true[0],true[1])
  if not np.isfinite(rawfield):status='left_map';break
  rawfield+=ctx['diurnal'][k]+ctx['constant'];hist['field'].append(float(rawfield));hist['baro'].append(ctx['baro'][k])
  # Vertical coil mount; inclination scenario 30 degrees, 2-degree direction-model mismatch.
  inc=ctx['inclination'];dot=np.sin(inc)*np.cos(bank)+np.cos(inc)*np.sin(bank)*np.sin(psi)
  amp=max(.02,1-dot*dot)/.75 if ci==0 else (.5+.5*(1-dot*dot))/.5
  hist['amplitude'].append(amp)
  # Roll/yaw gyro error after compensation, evaluated using measured heading; no true correction is fed to the filter.
  roll_rate=np.degrees((bank-bank_prev)/DT);yaw_rate=np.degrees(G*np.tan(bank)/speed);rot=roll_rate*np.cos(inc)*np.cos(psi)+yaw_rate*np.sin(inc)-(roll_rate+ctx['gyro_noise'][k,0])*np.cos(np.radians(30))*np.cos(hm)-(yaw_rate+ctx['gyro_noise'][k,1])*np.sin(np.radians(30))
  hist['rotation'].append(rot/15.3)
  if mode=='magnetic' and is_end:
   obs,good,quality=waveform(ctx,ci,read_no,np.arange(k+1),hist,cal,tune);read_no+=1;pending=(obs,good,quality,now-record/2)
  if mode=='magnetic' and k and (k%10==0 or is_avail):
   fk.propagate(S,air-last_air,now-last_pf,seed+1000003*k);last_air=air.copy();last_pf=now
   if is_avail and pending is not None:
    obs,good,quality,measurement_mid=pending;attempt+=1
    if good:
     points=measurement_mid+qoffs;lags=np.empty((3,3));ap=np.array(airprefix);tt=np.arange(len(ap))*DT
     for j,pt in enumerate(points):lags[j,:2]=air-np.array([np.interp(pt,tt,ap[:,0]),np.interp(pt,tt,ap[:,1])]);lags[j,2]=now-pt
     hs=np.interp(points,np.arange(len(hist['baro']))*DT,hist['baro'])
     S,w,nis,inlier,ok=fk.update(S,w,d['z'],d['z20'],d['z40'],d['fmap'],obs,q.CASES[ci][4],lags,hs,quad,seed+15485863*k)
     if not ok:status='no_supported_particles';break
     used+=1
    readings.append(dict(time_s=now,measurement_time_s=measurement_mid,field_nt=obs,valid=good,quality=quality));pending=None
   mean,r95,p200,ess,mc,ms=fk.estimate(S,w);est=mean[:2].copy();wind_est=mean[5:7]+mean[7:9]
  elif mode!='magnetic' and k:
   # Stand-alone dead reckoning retains only launch wind; no magnetic or truth pose corrections.
   if mode=='dr':est=ctx['gps']+air+ctx['windlaunch']*now
   mean[:2]=est;last_air=air.copy();last_pf=now
  err=np.linalg.norm(est-true)*1000;xt=min(projection(true,a,b)[0] for a,b in zip(plan[:-1],plan[1:]))*1000
  all_errors.append(err);all_r95.append(r95*1000);all_xt.append(xt)
  if k%10==0:coverage_checks.append(err<=r95*1000)
  if k%10==0 or np.linalg.norm(est-plan[-1])<=.020:rows.append(dict(time_s=now,true_x_km=true[0],true_y_km=true[1],est_x_km=est[0],est_y_km=est[1],error_m=err,r95_m=r95*1000,p200=p200,used=used,attempts=attempt,cross_track_m=xt,distance_km=distance,leg=leg,heading_bias_deg=np.degrees(mean[2]),speed_scale=mean[4],wind_e_ms=wind_est[0]*1000,wind_n_ms=wind_est[1]*1000,baro_bias_m=mean[9],nis=nis))
  if np.linalg.norm(est-plan[-1])<=.020:
   if leg=='out':arriveB=dict(time_s=now,miss_m=np.linalg.norm(true-ctx['B'])*1000,nav_error_m=err);leg='return';plan=ctx['back'];index=0
   else:arriveA=dict(time_s=now,goal_m=np.linalg.norm(true-ctx['gps'])*1000,launch_m=np.linalg.norm(true-ctx['A'])*1000);status='arrived';break
  if mode=='truth':wind_est=ctx['wind'][k]*.001
  va_est=max(5.,ctx['va'][k]/(1+mean[4]));radius=va_est*va_est/(G*np.tan(np.radians(25)));course,index=guide(plan,index,est,max(.060,3*va_est*.001,radius*.0007));normal=np.array([np.cos(course),-np.sin(course)]);desired=course-np.arcsin(np.clip(np.dot(wind_est,normal)/(va_est*.001),-.95,.95))
  measured_heading=psi if mode=='truth' else hm-mean[2];errh=wrap(desired-measured_heading);bank_target=np.clip(np.arctan(va_est*errh/(G*1.5)),-np.radians(25),np.radians(25));bank_prev=bank;bank+=np.clip(bank_target-bank,-np.radians(20)*DT,np.radians(20)*DT)
  psi=wrap(psi+G*np.tan(bank)/speed*DT);delta=(speed*np.array([np.sin(psi),np.cos(psi)])+ctx['wind'][k])*DT*.001;true+=delta;distance+=np.linalg.norm(delta)
 f=pd.DataFrame(rows);summary=dict(mission=mid,case=q.CASES[ci][0] if mode=='magnetic' else mode,speed=speed,profile=ctx['profile'],mode=mode,particles=N if mode=='magnetic' else 0,status=status,outbound_arrived=arriveB is not None,home_arrived=arriveA is not None,outbound_miss_m=arriveB['miss_m'] if arriveB else np.nan,home_miss_m=arriveA['launch_m'] if arriveA else np.nan,home_goal_m=arriveA['goal_m'] if arriveA else np.nan,time_s=float(now),distance_km=distance,nav_median_m=float(np.median(all_errors)),nav_p95_m=float(np.quantile(all_errors,.95)),nav_max_m=float(np.max(all_errors)),coverage=float(np.mean(coverage_checks)) if mode=='magnetic' else np.nan,within50=float(np.mean(np.array(all_errors)<=50)),within100=float(np.mean(np.array(all_errors)<=100)),within200=float(np.mean(np.array(all_errors)<=200)),cross_track_p95_m=float(np.quantile(all_xt,.95)),used=used,attempts=attempt,start_error_m=float(np.linalg.norm(ctx['gps']-ctx['A'])*1000),gyro_drift_scenario_dph=10 if ctx['profile']=='reference' else 100,return_shape='same_ground' if mid%2==0 else 'new_ground')
 if dense or mid==1000:
  tag=f'{mid:03d}_{int(speed)}_{ctx["profile"]}_{ci if mode=="magnetic" else mode}_n{N}';f.to_csv(R/'results'/f'trace_{tag}.csv',index=False);pd.DataFrame(readings).to_csv(R/'results'/f'readings_{tag}.csv',index=False)
 return summary

def run(d,shard=0,shards=1,benchmark=False):
 if benchmark:
  for mode in ['truth','dr','magnetic']:
   ctx=scenario(d,0,25.,'reference');start=time.monotonic();r=fly(d,ctx,0,4096,mode,True);print(mode,round(time.monotonic()-start,2),r,flush=True)
  return
 for mid in range(1000+shard,1100,shards):
  path=R/'results'/f'mission_{mid:03d}.csv'
  if path.exists():continue
  rows=[];start=time.monotonic()
  for speed,profile in [(15.,'reference'),(25.,'reference'),(60.,'reference'),(25.,'stress')]:
   ctx=scenario(d,mid,speed,profile)
   for mode in ['truth','dr']:rows.append(fly(d,ctx,0,4096,mode))
   for ci in range(4):rows.append(fly(d,ctx,ci,4096,'magnetic'))
  pd.DataFrame(rows).to_csv(path.with_suffix('.partial'),index=False);path.with_suffix('.partial').replace(path);print('Mission',mid,'24 runs',round(time.monotonic()-start,1),'s',flush=True)

if __name__=='__main__':
 p=argparse.ArgumentParser();p.add_argument('stage',choices=['benchmark','run']);p.add_argument('--shard',type=int,default=0);p.add_argument('--shards',type=int,default=1);a=p.parse_args();(R/f'worker_{a.stage}_{a.shard}.pid').write_text(str(os.getpid()));d=load();run(d,a.shard,a.shards,a.stage=='benchmark')
