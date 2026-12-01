"""Paired one-factor destination-error experiments; the previous model is untouched."""
import os
os.environ.setdefault('OPENBLAS_NUM_THREADS','1');os.environ.setdefault('OMP_NUM_THREADS','1')
from pathlib import Path
import argparse,json,hashlib,time
import numpy as np
import pandas as pd
import destination_engine as e
P=Path(__file__).resolve().parent;R=e.R;DEFAULT=dict(map_error=1.,heading=1.,gyro=1.,airspeed=1.,wind=1.,height=1.,temporal=1.,sensor=1.,dropout=0.)
LABELS=dict(map_error='Unresolved map + survey levelling',heading='Initial heading uncertainty',gyro='Gyro drift uncertainty',airspeed='Airspeed scale uncertainty',wind='Wind variation + launch estimate',height='Barometer bias',temporal='Temporal magnetic variation',sensor='Sensor random noise',dropout='Random lost readings')

def plan():
 rows=[dict(job='baseline',factor='baseline',level=1.,cfg=DEFAULT)]
 for factor in LABELS:
  levels=np.linspace(0,2,13) if factor not in ['gyro','dropout'] else (np.array([0,.25,.5,.75,1,1.5,2,3,4,6,8,10,15]) if factor=='gyro' else np.linspace(0,.6,13))
  for i,x in enumerate(levels):
   if np.isclose(x,DEFAULT[factor]):continue
   rows.append(dict(job=f'{factor}_{i:02d}',factor=factor,level=float(x),cfg={**DEFAULT,factor:float(x)}))
 packages={
 'calibrated_aiding':dict(heading=.25,gyro=.25,airspeed=.25,wind=.25,height=.2),
 'better_map':dict(map_error=.25),
 'aiding_and_map':dict(heading=.25,gyro=.25,airspeed=.25,wind=.25,height=.2,map_error=.25),
 'aiding_map_quiet_field':dict(heading=.25,gyro=.25,airspeed=.25,wind=.25,height=.2,map_error=.25,temporal=.2),
 'all_varied_errors_zero':dict(map_error=0.,heading=0.,gyro=0.,airspeed=0.,wind=0.,height=0.,temporal=0.,sensor=0.)}
 for k,v in packages.items():rows.append(dict(job=k,factor='package',level=np.nan,cfg={**DEFAULT,**v}))
 return rows

def variant(b,cfg):
 c={**b,'cfg':cfg}
 if cfg['wind']!=1:
  c['wind']=b['steady']+cfg['wind']*(b['wind']-b['steady'])
 if cfg['heading']!=1 or cfg['gyro']!=1:c['hb']=b['hb']+(cfg['heading']-1)*b['hb0']+(cfg['gyro']-1)*b['drift']*b['t']
 if cfg['airspeed']!=1:c['va']=b['va']+b['speed']*b['scale']*(cfg['airspeed']-1)
 if any(cfg[k]!=1 for k in ['wind','heading','gyro','airspeed']):
  h=b['heading']+c['hb'][0]+b['hnoise'][0];c['air0']=c['va'][0]*np.array([np.sin(h),np.cos(h)])*.001
  c['windlaunch']=b['windlaunch']+(c['wind'][0]-b['wind'][0])*.001-(c['air0']-b['air0'])+(cfg['wind']-1)*b['windnoise']*.001
 if cfg['height']!=1:c['height']=b['height']-(cfg['height']-1)*b['barobias']
 if cfg['temporal']!=1:c['diurnal']=b['diurnal']*cfg['temporal']
 c['fieldscale']=cfg['map_error'];c['levamp']=b['levamp']*cfg['map_error']
 return c

def freeze():
 R.mkdir(exist_ok=True);(R/'results').mkdir(exist_ok=True);(R/'figures').mkdir(exist_ok=True)
 inputs=['destination_engine.py','destination_sensitivity.py','field_kernel.py','ppm_waveform.py','realistic_navigation/results/waveform_calibration.csv','realistic_navigation/results/route_manifest.csv']
 config=dict(created='2026-11-27',mission_ids=[1000,1099],speed_ms=25,particles=4096,factors=LABELS,jobs=plan(),total_runs=len(plan())*200,primary_metric='True aircraft distance from fixed waypoint B at the first onboard arrival declaration (20 m estimated acceptance radius)',failure_policy='All 100 missions retained; missing destination arrival scores infinity for percentiles and fails distance thresholds',filter='Same nominal operational filter and priors for every run; no truth and no per-level retuning',sources={x:hashlib.sha256((P/x).read_bytes()).hexdigest() for x in inputs})
 f=R/'PLAN.json'
 if f.exists():assert json.loads(f.read_text())['sources']==config['sources'],'Frozen source changed'
 else:f.write_text(json.dumps(config,indent=2))
 return config

def check():
 import field_operation as original
 d=e.load();b=e.scenario(d,1000,25.,'reference');raw=pd.read_csv(P/'field_operation/results/all_missions.csv')
 for cfg in [DEFAULT,{**DEFAULT,'wind':.5,'heading':.25,'gyro':2,'airspeed':.4,'height':.2,'map_error':.5,'temporal':.2}]:
  direct=e.scenario(d,1000,25.,'reference',cfg);fast=variant(b,cfg)
  for key in ['hb','va','height','baro','wind','windlaunch','air0','diurnal','fieldscale','levamp']:
   np.testing.assert_allclose(direct[key],fast[key],rtol=1e-12,atol=1e-12,err_msg=key)
 for ci in [0,2]:
  r=e.fly(d,b,ci);old=raw[(raw.mission==1000)&(raw.speed==25)&(raw.profile=='reference')&(raw['case']==e.q.CASES[ci][0])].iloc[0]
  assert abs(r['outbound_miss_m']-old.outbound_miss_m)<1e-8,(r,old)
  assert r['status']=='destination_arrived' and r['home_arrived']==False
  print('Baseline destination matches frozen full mission:',ci,r['outbound_miss_m'],flush=True)
 # Independent check of actual goal, not a radius around the estimated home.
 for mid in range(6):
  r=e.fly(d,e.scenario(d,mid,25.,'reference'),0,4096,'truth');assert r['outbound_miss_m']<=20+1e-6
 assert len({r['job'] for r in plan()})==len(plan())
 assert len(plan())==114
 (R/'checks.json').write_text(json.dumps(dict(baseline_exact=True,variant_matches_full_generation=True,oracle_6_destinations_within20m=True,nominal_filter_unchanged=True),indent=2))
 print('Checks passed',flush=True)

def run(shard,shards):
 config=freeze();assert (R/'checks.json').exists();d=e.load();jobs=plan()
 for mid in range(1000+shard,1100,shards):
  path=R/'results'/f'mission_{mid}.csv'
  if path.exists():continue
  t=time.monotonic();b=e.scenario(d,mid,25.,'reference');rows=[]
  for job in jobs:
   ctx=variant(b,job['cfg'])
   for ci in [0,2]:
    r=e.fly(d,ctx,ci,4096,'magnetic');r.update(job=job['job'],factor=job['factor'],level=job['level']);rows.append(r)
  pd.DataFrame(rows).to_csv(path.with_suffix('.partial'),index=False);path.with_suffix('.partial').replace(path)
  print(mid,len(rows),'runs',round(time.monotonic()-t,1),'s',flush=True)
if __name__=='__main__':
 a=argparse.ArgumentParser();a.add_argument('stage',choices=['check','run']);a.add_argument('--shard',type=int,default=0);a.add_argument('--shards',type=int,default=1);a=a.parse_args();freeze()
 if a.stage=='check':check()
 else:run(a.shard,a.shards)
