"""Predetermined altitude, waveform and finite-support controls."""
import os
os.environ.setdefault('OPENBLAS_NUM_THREADS','1');os.environ.setdefault('OMP_NUM_THREADS','1')
from pathlib import Path
import argparse,json
import numpy as np
import pandas as pd
from scipy.fft import rfft2,irfft2,rfftfreq,fftfreq
import stress as q
import study as s
import continuous_study as c
from continuous_kernel import navigate
import ppm_waveform as w
R=c.R

def local_data(d,rid):
    paths=np.load(R/'routes.npz')['paths'];a=dict(np.load(R/'truth_fields.npz'));local={**d};local['paths']=np.repeat(paths[rid:rid+1],12,axis=0)
    for key in ['fpaths','f072paths']:local[key]=np.repeat(a[key][rid:rid+1],12,axis=0)
    for key in ['u_base','lev']:local[key]=np.repeat(a[key][rid:rid+1],120,axis=0)
    local['turns']=np.zeros((12,2));return local

def prior_for(o,rid,mode):
    rng=np.random.default_rng([20261128,rid,40]);center=rng.normal(0,.05,2)
    if mode=='regional':center=rng.uniform(-8,8,2)
    if mode=='outside':center=np.array([12.*rng.choice([-1,1]),rng.uniform(-5,5)])
    return [o['tx'][0]+center[0],o['ty'][0]+center[1],-.05 if mode=='tracking' else 10.]

def score_run(d,local,rid,ci,speed,o,z,valid,N,mode,tag,window=None):
    sch=o['sch'];_,tg,dr,*_=q.common(local,rid,speed,'moving',ci);packed=c.pack_dr(tg,*dr[1],sch,ci);prior=prior_for(o,rid,mode)
    if window is None:f=c.run_filter(d,sch,*packed,z,valid,ci,prior,N,130000+rid*100+int(speed))
    else:
        delta=np.column_stack([np.r_[0,np.diff(packed[0][2])],np.r_[0,np.diff(packed[1][2])]])
        lag=np.column_stack([packed[0][2]-packed[0][1],packed[1][2]-packed[1][1]])
        span=np.column_stack([packed[0][3]-packed[0][0],packed[1][3]-packed[1][0]])
        lag-=window[0]*span/q.CASES[ci][3];span*=window[1]/q.CASES[ci][3]
        params=c.PARAM.copy();params[3]=np.sqrt(.3**2+(speed*np.radians(.2))**2/2)
        result=navigate(d['z'],d['fmap'],sch['avail'],delta,lag,span,z,valid,np.full(len(z),q.CASES[ci][4]),np.array(prior),params,130000+rid*100+int(speed),N);f=pd.DataFrame(result,columns=c.COL)
    meta=dict(route=rid,trial=rid,case=q.CASES[ci][0],speed=speed,particles=N,mode=mode,scenario=tag,split='evaluation')
    return c.score(f,o['xa'],o['ya'],packed[0][2],packed[1][2],prior,[o['tx'][0],o['ty'][0]],meta)

def controls(d):
    rows=[]
    for rid in range(20,24):
        local=local_data(d,rid)
        for ci in [0,2]:
            for mode in ['tracking','regional']:
                speed=60. if mode=='tracking' else 25.;o=q.observations(local,rid,speed,ci)
                for N in ([2048,8192] if mode=='tracking' else [32768,131072]):
                    dest=R/'results'/f'countcheck_{rid}_{ci}_{mode}_{N}.csv'
                    if dest.exists():continue
                    f=score_run(d,local,rid,ci,speed,o,o['base'],o['sch']['attempt'],N,mode,'independent');f.to_csv(dest,index=False);print(dest.name,flush=True)
            for ci2 in [ci]:
                o=q.observations(local,rid,25.,ci2);f=score_run(d,local,rid,ci2,25.,o,o['base'],o['sch']['attempt'],65536,'outside','outside_prior');f.to_csv(R/'results'/f'outside_{rid}_{ci2}.csv',index=False)

def upward(z,h,pad=128):
    zz=np.pad(np.nan_to_num(z),(pad,pad));ny,nx=zz.shape;ky=fftfreq(ny,.0375)[:,None];kx=rfftfreq(nx,.0375)[None,:];spec=rfft2(zz);spec*=np.exp(-2*np.pi*np.hypot(kx,ky)*h*.001);out=irfft2(spec,s=zz.shape);return out[pad:-pad,pad:-pad].astype('float32')

def altitude(d):
    # A planar-field sensitivity test; exact known height is an optimistic compensation control.
    maps={}
    for h in [10,20]:
        path=R/f'z_above_{h}.npy'
        if not path.exists():np.save(path,upward(d['z'],h))
        maps[h]=np.load(path,mmap_mode='r')
    rows=[]
    for rid in range(20,24):
        local=local_data(d,rid)
        for ci in [0,2]:
            for h in [10,20]:
                truth={**local,'z':maps[h]};o=q.observations(truth,rid,25.,ci)
                for model in ['survey_height','known_height']:
                    filt=d if model=='survey_height' else {**d,'z':maps[h]}
                    f=score_run(filt,truth,rid,ci,25.,o,o['base'],o['sch']['attempt'],4096,'tracking',f'height_{h}_{model}')
                    row=f.iloc[-1].to_dict();row['height_above_survey_m']=h;row['height_model']=model;rows.append(row)
    pd.DataFrame(rows).to_csv(R/'results/altitude_endpoints.csv',index=False)
    # Periodic analytic mode: upward continuation attenuates a known wavelength exactly.
    n=128;x=np.arange(n)*.0375;test=np.broadcast_to(np.cos(2*np.pi*x/(n*.0375)),(n,n));factor=np.exp(-2*np.pi*.02/(n*.0375));spec=rfft2(test);k=np.hypot(fftfreq(n,.0375)[:,None],rfftfreq(n,.0375)[None,:]);actual=irfft2(spec*np.exp(-2*np.pi*k*.02),s=test.shape);assert np.max(abs(actual-test*factor))<1e-10
    (R/'results/altitude_model.json').write_text(json.dumps({'height_above_survey_m':[10,20],'continuation':'Planar anomaly Fourier upward continuation, exp(-|k| delta_h)','terrain_following_model':False,'known_height_control':'Exact height; no barometer error in this sensitivity control','nan_and_boundary_handling':'NaNs filled with zero and 128-cell zero padding. Routes selected >=15 km inside valid survey; no down-continuation.','analytic_sinusoid_test_passed':True},indent=2));print('Altitude sensitivity complete',flush=True)

def window_stats(ci):
    record=q.CASES[ci][3];t=np.linspace(0,record,4097);a=np.exp(-2*t/w.T2[ci]);mu=np.trapezoid(t*a,t)/np.trapezoid(a,t);den=np.trapezoid(a*(t-mu)**2,t)
    v=a*(t-mu);cum=np.r_[0,np.cumsum((v[1:]+v[:-1])*.5*np.diff(t))];kernel=np.maximum((cum[-1]-cum)/den,0);kernel/=np.trapezoid(kernel,t)
    mean=np.trapezoid(t*kernel,t);var=np.trapezoid((t-mean)**2*kernel,t)
    return mean-record/2,np.sqrt(12*var)

def waveform_observations(local,rid,speed,ci,o):
    cal=pd.read_csv(R/'results/waveform_calibration.csv').iloc[ci];period,pol,record=q.CASES[ci][1:4];t=(np.arange(int(np.ceil(record*w.FS)))+.5)/w.FS;t=t[t<record]
    sch=o['sch'];indices=np.flatnonzero(sch['attempt']);ss,x,y=local['paths'][0]
    fieldpath=s.lookup(local['z'],x,y)+local['u_base'][rid]*local['fpaths'][0]+local['lev'][rid]
    _,tg,_,day,_,roll,yaw=q.common(local,rid,speed,'moving',ci);constant=np.random.default_rng([7700,rid%12,rid//12]).normal(0,100.)
    # Tuning derives from the external starting-position prior/map, never the true position.
    prior=prior_for(o,rid,'tracking');gx,gy=np.meshgrid(np.linspace(prior[0]-.15,prior[0]+.15,9),np.linspace(prior[1]-.15,prior[1]+.15,9));field_est=np.nanmedian(s.lookup(local['z'],gx.ravel(),gy.ravel()))
    full_window=1700 if ci==0 else 9000;reference=np.round(field_est/full_window)*full_window;window=full_window/2
    env=(1-np.exp(-pol/w.T1[ci]))*np.exp(-t/w.T2[ci]);rng=np.random.default_rng([20261128,rid,int(speed),ci,61]);z=np.zeros(len(sch['t']));valid=sch['attempt'].copy();quality=np.full(len(z),np.nan)
    for start in range(0,len(indices),64):
        ix=indices[start:start+64];times=sch['t'][ix,None]+t-record/2;distance=times*speed*.001
        field=np.interp(distance,ss,fieldpath)+np.interp(times,tg,day)+constant
        # Known clock specification; no perfect per-reading correction is supplied to the filter.
        ppm=.001/w.BMAIN*1e6 if ci==0 else .5;field=(w.BMAIN+field)*(1+ppm*1e-6)-w.BMAIN
        base=field-reference;phase=np.column_stack([np.zeros(len(ix)),np.cumsum((base[:,1:]+base[:,:-1])*.5/w.FS,axis=1)])*2*np.pi*w.GAMMA
        phi=rng.uniform(-np.pi,np.pi,(len(ix),1));jitter=rng.normal(0,cal.extra_frequency_jitter_nt,(len(ix),1));phase+=2*np.pi*w.GAMMA*jitter*t;noise=(rng.normal(size=phase.shape)+1j*rng.normal(size=phase.shape))*cal.noise_complex_rms/np.sqrt(2)
        signal=env*np.exp(1j*(phase+phi))+noise;vals,qual=w.estimate(signal,t,w.T2[ci],window)
        z[ix]=vals+reference;quality[ix]=qual;valid[ix] &= (qual>=cal.quality_threshold)&(abs(vals)<.99*window)
    return z,valid,quality,reference

def waveform_nav(d):
    rows=[]
    for rid in range(20,24):
        local=local_data(d,rid)
        for ci in [0,2]:
            for speed in [25.,60.]:
                o=q.observations(local,rid,speed,ci);z,valid,quality,reference=waveform_observations(local,rid,speed,ci,o)
                for mode,window in [('uniform_window',None),('phase_weighted_window',window_stats(ci))]:
                    f=score_run(d,local,rid,ci,speed,o,z,valid,4096,'tracking',mode,window=window);f['quality']=quality;f['observation_nt']=z;f['reading_valid']=valid;f.to_csv(R/'results'/f'wave_nav_{rid}_{ci}_{int(speed)}_{mode}.csv',index=False)
                    row=f.iloc[-1].to_dict();row['valid_readings']=valid.sum();row['attempts']=o['sch']['attempt'].sum();row['tuning_reference_nt']=reference;rows.append(row)
        print('Waveform navigation route',rid,'complete',flush=True)
    pd.DataFrame(rows).to_csv(R/'results/waveform_navigation_endpoints.csv',index=False)
    (R/'results/waveform_window.json').write_text(json.dumps({q.CASES[ci][0]:{'effective_time_shift_s':window_stats(ci)[0],'equivalent_uniform_window_s':window_stats(ci)[1]} for ci in [0,2]},indent=2))

if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('stage',choices=['controls','altitude','waveform']);a=p.parse_args();(R/f'worker_extra_{a.stage}.pid').write_text(str(os.getpid()));d=q.load_data()
    {'controls':controls,'altitude':altitude,'waveform':waveform_nav}[a.stage](d)
