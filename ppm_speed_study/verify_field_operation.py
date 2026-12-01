"""Check field-use simulation completeness, timing and source provenance."""
from pathlib import Path
import json,hashlib,subprocess,sys
import numpy as np
import pandas as pd
import field_operation as f
P=f.P;R=f.R
config=json.loads((R/'results/frozen_config.json').read_text())
assert hashlib.sha256((P/'realistic_navigation/results/waveform_calibration.csv').read_bytes()).hexdigest()==config['input_waveform_calibration_sha256']
for name,h in config['sources'].items():assert hashlib.sha256((P/name).read_bytes()).hexdigest()==h,(name,'source changed')
a=pd.read_csv(R/'results/all_missions.csv');assert len(a)==2400 and set(a.mission)==set(range(1000,1100));assert (a.groupby(['case','speed','profile']).size()==100).all()
assert not a.duplicated(['mission','case','speed','profile']).any();assert ((a.used<=a.attempts)&(a.attempts>=0)).all()
assert a.nav_median_m.notna().all();assert (a.nav_p95_m>=a.nav_median_m).all();assert ((a.coverage.dropna()>=0)&(a.coverage.dropna()<=1)).all()
g=a[a['mode'].eq('truth')];assert g.status.isin(['arrived','height_outside_map_model']).all(),g.status.value_counts()
assert g.loc[g.home_arrived,'home_goal_m'].max()<=20.0001 and g.loc[g.outbound_arrived,'outbound_miss_m'].max()<=20.0001
for ci,case in enumerate(f.q.CASES):
 T,pol,rec=case[1:4];r=pd.read_csv(R/'results'/f'readings_1000_25_reference_{ci}_n4096.csv')
 assert len(r)>0 and abs(r.time_s.iloc[0]-T)<1e-8
 assert np.max(abs(r.time_s-r.measurement_time_s-(T-pol-rec/2)))<1e-8
 assert np.max(abs(r.time_s.diff().dropna()-T))<1e-8
 assert (r.measurement_time_s<=r.time_s).all()
checks=pd.read_csv(R/'results/particle_checks.csv');assert len(checks)==32 and set(checks.particles)=={2048,4096,8192,16384}
subprocess.run([sys.executable,str(P/'check_field_operation.py')],check=True)
# Determinism and spatial revisit check, separate numerical-check mission.
d=f.load();ctx=f.scenario(d,2000,25.,'reference');r=f.fly(d,ctx,0,4096,'magnetic',False);old=checks[checks.mission.eq(2000)&checks.case.eq('Lite buffer')&checks.particles.eq(4096)].iloc[0]
for name in ['nav_median_m','nav_p95_m','outbound_miss_m','home_miss_m','time_s']:
 if np.isfinite(old[name]):assert abs(float(old[name])-float(r[name]))<1e-8,(name,old[name],r[name])
x,y=ctx['A'];args=[d['z'],d['z20'],d['z40'],d['fmap'],x,y,20.,ctx['wave'],ctx['level'],ctx['amp'],ctx['levamp'],ctx['fieldscale']];v1=f.field(*args);v2=f.field(*args);assert v1==v2
# No future physical source needs to be consulted by the particle update API.
import inspect
assert not {'truth','true_x','true_y','true_wind'}.intersection(inspect.signature(f.fk.update.py_func).parameters)
result={'software_and_data_checks_passed':True,'evaluation_missions':100,'mission_runs':2400,'particle_checks':32,'speeds_ms':[15,25,60],'stress_at_ms':25,'all_nonarrivals_retained':True,'initial_gnss_only':True,'no_ground_speed_truth_after_start':True,'wind_estimated':True,'all_four_sensor_delivery_schedules_checked':True,'spatial_revisit_exact':True,'repeatability_checked':True,'truth_control_failed_guidance':int((~g.status.isin(['arrived','height_outside_map_model'])).sum()),'height_support_events_oracle':int(g.status.eq('height_outside_map_model').sum()),'flight_validated':False,'deployed_pico_firmware_confirmed':False,'platform_interference_included':False}
(R/'results/verification.json').write_text(json.dumps(result,indent=2))
src=['field_operation.py','field_kernel.py','field_convergence.py','analyze_field_operation.py','verify_field_operation.py','ppm_waveform.py','check_field_operation.py'];prov={'configuration':config,'verification':result,'sources':{name:hashlib.sha256((P/name).read_bytes()).hexdigest() for name in src},'map_sha256':'36dfbe0fcd599a43e5354268005a1fa2409db0ce622c01ad77072171dcad7017','map_source':str(f.q.s.SOURCE),'numerical_environment':{'python':sys.version,'numpy':np.__version__,'pandas':pd.__version__},'interpretation':'Conditional closed-loop operating scenario, not measured aircraft or instrument performance.'}
(R/'results/provenance.json').write_text(json.dumps(prov,indent=2));print(json.dumps(result,indent=2))
