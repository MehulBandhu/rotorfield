"""Reference decaying-precession signal and single-tone frequency estimator.

This is a complex-baseband reference, not the unavailable PPM firmware. Noise
is calibrated to supplied stationary reading RMS, not measured ADC noise.
"""
import os
os.environ.setdefault('OPENBLAS_NUM_THREADS','1')
from pathlib import Path
import json
import numpy as np
import pandas as pd
from scipy.fft import fft,fftfreq,next_fast_len
import stress as q
P=Path(__file__).resolve().parent;R=P/'realistic_navigation';GAMMA=.04257638543;FS=512.;BMAIN=43000.
T2=[1.2,.35,.35,.35];T1=[1.5,.25,.25,.25];FLOOR=[.04,.50,.77,2.1]

def estimate(signal,t,t2,window_nt):
    env=np.exp(-t/t2);weighted=signal*env
    nf=next_fast_len(8*len(t));freq=fftfreq(nf,1/FS);allowed=np.abs(freq)<=window_nt*GAMMA
    spectrum=np.abs(fft(weighted,n=nf,axis=1))**2;spectrum[:,~allowed]=-1
    f=freq[np.argmax(spectrum,axis=1)]
    # Newton refinement maximizes the unknown-complex-amplitude profile likelihood.
    for _ in range(5):
        e=np.exp(-2j*np.pi*f[:,None]*t);v=weighted*e;a=v.sum(axis=1);b=(v*(-2j*np.pi*t)).sum(axis=1);c=(v*(-(2*np.pi*t)**2)).sum(axis=1)
        first=2*np.real(b*a.conj());second=2*np.real(c*a.conj()+b*b.conj())
        step=np.where(second<0,first/np.minimum(second,-1e-15),0);f-=np.clip(step,-.25/max(t[-1],1e-6),.25/max(t[-1],1e-6));f=np.clip(f,-window_nt*GAMMA,window_nt*GAMMA)
    proj=np.abs((weighted*np.exp(-2j*np.pi*f[:,None]*t)).sum(axis=1))
    quality=proj/np.sqrt(np.sum(env**2)*np.sum(np.abs(signal)**2,axis=1))
    return f/GAMMA,quality

def signals(ci,speed,gradient,noise_sd,seed,n=256,rotation=0.,buffer=True):
    name,period,pol,record,sigma=q.CASES[ci];t=(np.arange(int(np.ceil(record*FS)))+.5)/FS;t=t[t<record]
    field=300.+gradient*speed*(t-record/2)+rotation/15.3
    ppm=0.001/BMAIN*1e6 if ci==0 else .5
    field=(BMAIN+field)*(1+ppm*1e-6)-BMAIN
    phase=2*np.pi*GAMMA*np.r_[0,np.cumsum((field[1:]+field[:-1])*.5/FS)]
    amp=(1-np.exp(-pol/T1[ci]))*np.exp(-t/T2[ci]);rng=np.random.default_rng(seed)
    phi=rng.uniform(-np.pi,np.pi,(n,1));jitter=rng.normal(0,np.sqrt(max(0,sigma**2-FLOOR[ci]**2)),(n,1)) if buffer else np.zeros((n,1));noise=(rng.normal(size=(n,len(t)))+1j*rng.normal(size=(n,len(t))))*noise_sd/np.sqrt(2)
    signal=amp*np.exp(1j*(phase+phi+2*np.pi*GAMMA*jitter*t))+noise
    return t,signal

def run():
    calibration=[];cal={}
    for ci,case in enumerate(q.CASES):
        low,high=0.,5.
        for _ in range(15):
            sd=(low+high)/2;t,sig=signals(ci,0,0,sd,2026112810+ci,n=384,buffer=False);val,quality=estimate(sig,t,T2[ci],850 if ci==0 else 4500);rms=np.sqrt(np.mean((val-300)**2))
            if rms<FLOOR[ci]:low=sd
            else:high=sd
        sd=(low+high)/2;t,sig=signals(ci,0,0,sd,2026112810+ci,n=384,buffer=False);v,qual=estimate(sig,t,T2[ci],850 if ci==0 else 4500)
        cal[ci]=sd;calibration.append(dict(case=case[0],noise_complex_rms=sd,target_nt=case[4],clean_signal_target_nt=FLOOR[ci],extra_frequency_jitter_nt=np.sqrt(case[4]**2-FLOOR[ci]**2),calibration_rms_nt=np.sqrt(np.mean((v-300)**2)),quality_threshold=float(np.quantile(qual,.01)),t1_model_s=T1[ci],t2_model_s=T2[ci],sample_rate_baseband_hz=FS))
    pd.DataFrame(calibration).to_csv(R/'results/waveform_calibration.csv',index=False)
    rows=[];raw=[]
    for ci,case in enumerate(q.CASES):
        for grad in [-2.,-.5,-.1,0.,.1,.5,2.]:
            for speed in [0.,5.,10.,15.,25.,40.,60.]:
                t,sig=signals(ci,speed,grad,cal[ci],2026112900+ci,n=256);v,quality=estimate(sig,t,T2[ci],850 if ci==0 else 4500);error=v-300
                rows.append(dict(case=case[0],speed=speed,gradient_nt_m=grad,n=len(v),bias_nt=error.mean(),rms_nt=np.sqrt(np.mean(error**2)),sd_nt=error.std(ddof=1),p95_abs_nt=np.quantile(abs(error),.95),low_quality_fraction=np.mean(quality<calibration[ci]['quality_threshold'])))
                if grad in [0.,.5,2.] and speed in [0.,25.,60.]:
                    for j,(er,qu) in enumerate(zip(error,quality)):raw.append(dict(case=case[0],speed=speed,gradient_nt_m=grad,rep=j,error_nt=er,quality=qu))
        # Independent validation seed; no adjustment after observing these errors.
        t,sig=signals(ci,0,0,cal[ci],2026113000+ci,n=512);v,qu=estimate(sig,t,T2[ci],850 if ci==0 else 4500)
        calibration[ci]['validation_rms_nt']=float(np.sqrt(np.mean((v-300)**2)));calibration[ci]['calibration_pass']=bool(abs(calibration[ci]['calibration_rms_nt']/FLOOR[ci]-1)<.02);calibration[ci]['validation_within_20pct']=bool(abs(calibration[ci]['validation_rms_nt']/case[4]-1)<.20)
        # Noise-free stationary signal recovers the known field and clock offset.
        t,sig=signals(ci,0,0,0,123,n=2,buffer=False);v,_=estimate(sig,t,T2[ci],850 if ci==0 else 4500)
        clock=(BMAIN+300)*((.001/BMAIN) if ci==0 else .5e-6)
        assert np.max(abs(v-300-clock))<1e-5
    pd.DataFrame(rows).to_csv(R/'results/waveform_summary.csv',index=False);pd.DataFrame(raw).to_csv(R/'results/waveform_errors.csv',index=False)
    pd.DataFrame(calibration).to_csv(R/'results/waveform_calibration.csv',index=False)
    (R/'results/waveform_model.json').write_text(json.dumps({'gamma_hz_nt':GAMMA,'base_field_nt':BMAIN,'estimator':'FFT initialized decaying single-tone profile least squares; five Newton refinements','signal':'Complex analytic baseband; phase integrates the changing field','t1_t2':'Model scenarios, not measured','input_noise':'Clean waveform noise calibrated to the supplied model-floor upper bound. Additional Gaussian per-cycle frequency jitter fills the buffered noise budget. Both are model assumptions; the split is not measured.','motion':'Linear along-track magnetic gradients, both signs, at specified speeds','rotation':'Frequency shift can be injected; no platform field','deployed_Pico_estimator_source_confirmed':False,'archived_STM32_estimator_source_available':True,'gamma_reference':'NIST CODATA 2022 shielded proton in water, sphere, 25 C','gamma_reference_url':'https://physics.nist.gov/cgi-bin/cuu/Value?gammappbar','used_for_main_navigation_ensemble':False,'meaning':'Separate signal-level sensitivity experiment; main navigation ensembles retain buffered scalar-noise observations. No claim of hardware validation.'},indent=2));print('Waveform reference model and independent validation complete',flush=True)
if __name__=='__main__':run()
