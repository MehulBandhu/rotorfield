"""Run the archived STM32 DSP on host-generated ADC records.

Acquisition, relay and DMA I/O are stubbed. Coarse scan, biquad, crossing-time
fit and result math are copied from measure.c. This is NOT confirmed Pico code.
"""
from pathlib import Path
import ctypes,subprocess,json,hashlib,re
import numpy as np
import pandas as pd
import stress as q
from ppm_waveform import FLOOR,T1,T2
P=Path(__file__).resolve().parent;R=P/'realistic_navigation';S=R/'source_snapshots';FS=40000000/960;GAMMA=.042576384

def replace_function(s,name,replacement):
 match=re.search(r'[^\n]*\b'+name+r'\([^;]*?\)\s*\{',s)
 if not match:raise ValueError(name)
 start=match.start();i=match.end();depth=1
 while depth:
  if s[i]=='{':depth+=1
  if s[i]=='}':depth-=1
  i+=1
 return s[:start]+replacement+s[i:]

def build():
 original=(S/'measure.c').read_text();header=(S/'measure.h').read_text();header='\n'.join(x for x in header.splitlines() if not x.startswith('#'))
 body=original.replace('#include "measure.h"','').replace('#include "acq.h"','')
 body=replace_function(body,'sample_at','static inline int16_t sample_at(uint32_t i) { return host_samples[i]; }')
 body=replace_function(body,'wait_samples','static void wait_samples(uint32_t n) { if (acq_count<n) acq_count=n; }')
 body=replace_function(body,'relays_polarise','static void relays_polarise(const meas_cfg_t *cfg, meas_result_t *r) { (void)cfg; (void)r; }')
 prefix='''#include <stdint.h>\n#include <stdbool.h>\n#include <math.h>\n#include <string.h>\n#define FS_NOMINAL (40000000.0/960.0)\n#define HZ_PER_NT 0.042576384\n#define ACQ_RING (1U<<30)\n#define DMA_HALF 256\nstatic const int16_t *host_samples;\nstatic uint32_t acq_count;\nstatic void acq_start(void) { acq_count=0; }\nstatic void acq_stop(void) {}\n'''
 api='''\nint host_measure(const int16_t *samples, int n, int ms, double *out) {
 if(n<(uint32_t)(ms*FS_NOMINAL/1000.0))return -1;
 host_samples=samples;meas_cfg_t cfg={3000,(uint32_t)ms,43000.,43000.*HZ_PER_NT*.7,43000.*HZ_PER_NT*1.3};
 meas_result_t r;measure_run(&cfg,&r,1.0);
 out[0]=r.field_nt;out[1]=r.freq_hz;out[2]=r.ok;out[3]=r.n_cross;out[4]=r.snr;out[5]=r.t_decay_ms;out[6]=r.resid_ns;out[7]=r.coarse_hz;return 0;
}\n'''
 source=S/'host_measure.c';source.write_text(prefix+header+body+api);lib=S/'host_measure.dylib';subprocess.run(['/usr/bin/cc','-O2','-dynamiclib','-o',str(lib),str(source)],check=True)
 dll=ctypes.CDLL(str(lib));fn=dll.host_measure;fn.argtypes=[ctypes.POINTER(ctypes.c_int16),ctypes.c_int,ctypes.c_int,ctypes.POINTER(ctypes.c_double)];fn.restype=ctypes.c_int;return fn

def records(fn,ci,noise,speed=0,gradient=0,n=64,seed=123,buffer=False):
 record=q.CASES[ci][3];count=int(round(record*1000)*FS/1000);t=np.arange(count)/FS;field=43000.+gradient*speed*(t-record/2);phase=2*np.pi*GAMMA*np.r_[0,np.cumsum((field[1:]+field[:-1])*.5/FS)];amp=600*(1-np.exp(-q.CASES[ci][2]/T1[ci]))*np.exp(-t/T2[ci]);rng=np.random.default_rng(seed);rows=[]
 for j in range(n):
  phi=rng.uniform(-np.pi,np.pi);jitter=rng.normal(0,np.sqrt(q.CASES[ci][4]**2-FLOOR[ci]**2)) if buffer else 0.
  raw=amp*np.cos(phase+phi+2*np.pi*GAMMA*jitter*t)+rng.normal(0,noise,len(t));adc=np.clip(np.rint(raw),-32768,32767).astype(np.int16);out=np.zeros(8)
  status=fn(adc.ctypes.data_as(ctypes.POINTER(ctypes.c_int16)),len(adc),int(round(record*1000)),out.ctypes.data_as(ctypes.POINTER(ctypes.c_double)));assert status==0;rows.append(out)
 return np.array(rows)

def run():
 fn=build();cal=[];summary=[]
 for ci,case in enumerate(q.CASES):
  lo,hi=0.,2500.
  for _ in range(12):
   sd=(lo+hi)/2;a=records(fn,ci,sd,n=48,seed=20261128100+ci);rms=np.sqrt(np.mean((a[:,0]-43000)**2))
   if rms<FLOOR[ci]:lo=sd
   else:hi=sd
  sd=(lo+hi)/2;a=records(fn,ci,sd,n=64,seed=20261128200+ci);cal.append(dict(case=case[0],adc_noise_rms_counts=sd,clean_target_nt=FLOOR[ci],independent_clean_rms_nt=np.sqrt(np.mean((a[:,0]-43000)**2)),record_s=case[3],relaxation_model_s=T2[ci]))
  for speed in [0.,25.,60.]:
   for grad in [0.,.5,2.]:
    a=records(fn,ci,sd,speed,grad,n=64,seed=20261128300+ci,buffer=True);err=a[:,0]-43000;summary.append(dict(case=case[0],speed=speed,gradient_nt_m=grad,n=64,bias_nt=err.mean(),rms_nt=np.sqrt(np.mean(err**2)),p95_abs_nt=np.quantile(abs(err),.95),firmware_ok_fraction=a[:,2].mean(),median_snr=np.median(a[:,4]),median_crossings=np.median(a[:,3])))
  # A noise-free known constant must recover frequency; finite ADC interpolation permits 0.03 nT.
  a=records(fn,ci,0,n=8,seed=19);assert np.max(abs(a[:,0]-43000))<.03
  print('Archived estimator:',case[0],'complete',flush=True)
 pd.DataFrame(cal).to_csv(R/'results/archived_estimator_calibration.csv',index=False);pd.DataFrame(summary).to_csv(R/'results/archived_estimator_summary.csv',index=False)
 (R/'results/archived_estimator.json').write_text(json.dumps({'source':'PPM-01_RevA_package.zip, firmware/src/measure.c','source_sha256':hashlib.sha256((S/'measure.c').read_bytes()).hexdigest(),'compiled_host_source_sha256':hashlib.sha256((S/'host_measure.c').read_bytes()).hexdigest(),'reused_math':'Original Goertzel scan, Q=6 biquad, interpolated upward crossings and amplitude-squared weighted period fit','stubs':'Relay operations, DMA wait, ring read and acquisition start/stop only. Direct immutable input buffer; no live hardware.','sample_rate_hz':FS,'gamma_hz_nt':GAMMA,'deployed_Pico_identity_confirmed':False,'interpretation':'Archived-estimator sensitivity benchmark, not current firmware or toroid validation. Synthetic waveform/noise/relaxation assumptions remain. Do not pool with the 100-route navigation study.','realizations':4*3*3*64},indent=2))
if __name__=='__main__':run()
