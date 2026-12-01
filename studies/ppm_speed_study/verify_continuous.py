"""Completion, provenance, timing and numerical verification; fail closed."""
from pathlib import Path
import sys
sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from source_integrity import matches_frozen_source
from pathlib import Path
import json,hashlib,subprocess,sys
import numpy as np
import pandas as pd
P=Path(__file__).resolve().parent;R=P/'realistic_navigation'
def sha(p):return hashlib.sha256(Path(p).read_bytes()).hexdigest()
config=json.loads((R/'results/frozen_config.json').read_text())
for name,h in config['source_sha256'].items():assert matches_frozen_source(P / name, h),(name,'changed since freeze')
parent=json.loads((P/'stress/results/provenance.json').read_text())
for group in ['source_sha256','original_sources']:
 for p,h in parent[group].items():assert matches_frozen_source(p, h),(p,'parent changed')
subprocess.run([sys.executable,str(P/'check_continuous.py')],check=True)
manifest=pd.read_csv(R/'results/route_manifest.csv');assert len(manifest)==120 and manifest.route.is_unique
paths=np.load(R/'routes.npz')['paths'];assert paths.shape==(120,3,5001)
dev=manifest[manifest.split.eq('development')];ev=manifest[manifest.split.eq('evaluation')]
centers=ev[['center_x_km','center_y_km']].to_numpy();dc=dev[['center_x_km','center_y_km']].to_numpy();sep=np.min(np.linalg.norm(centers[:,None]-dc[None,:],axis=2));assert sep>=8
for mode,n in [('tracking',4800),('regional',400)]:
 files=list((R/mode).glob('route_*.csv'));assert len(files)==100,(mode,len(files))
 full=pd.concat([pd.read_csv(p) for p in files]);end=full.sort_values('time_s').groupby(['route','case','scenario','speed']).tail(1)
 assert len(end)==n and end.route.nunique()==100
 assert set(end.route)==set(range(20,120));assert (end.time_s*end.speed-10000).abs().max()<1e-6
 assert ((end.p200.dropna()>=0)&(end.p200.dropna()<=1+1e-10)).all();assert (end.used.dropna()>=0).all()
 assert not end.duplicated(['route','case','scenario','speed']).any()
 if mode=='tracking':assert (end.groupby(['case','scenario','speed']).size()==100).all()
 else:assert (end.groupby('case').size()==100).all()
cal=pd.read_csv(R/'results/waveform_calibration.csv');assert cal.calibration_pass.all() and cal.validation_within_20pct.all()
assert len(pd.read_csv(R/'results/waveform_summary.csv'))==196
assert len(pd.read_csv(R/'results/waveform_navigation_endpoints.csv'))==32
assert len(pd.read_csv(R/'results/altitude_endpoints.csv'))==32
assert len(list((R/'results').glob('paired_c*.csv')))==6
assert len(list((R/'results').glob('countcheck*.csv')))==32
assert len(list((R/'results').glob('outside_2[0-3]_*.csv')))==8
assert len(pd.read_csv(R/'results/archived_estimator_summary.csv'))==36
assert len(pd.read_csv(R/'results/existing_ppm_log_audit.csv'))==3

pair=pd.read_csv(R/'results/paired_summary.csv');assert len(pair)==6 and set(pair.particles)=={32768,65536,131072}
for p in list((R/'results').glob('paired_c*.csv'))+list((R/'results').glob('wave_nav*.csv')):
 f=pd.read_csv(p);assert f.time_s.is_monotonic_increasing;assert f.used.diff().dropna().min()>=0
result={'passed':True,'tracking_runs':4800,'regional_runs':400,'original_paired_runs':6,'particle_count_checks':32,'outside_prior_controls':8,'altitude_runs':32,'waveform_navigation_runs':32,'waveform_signal_realizations':196*256,'heldout_routes':100,'reserved_development_routes':20,'min_evaluation_to_development_center_km':float(sep),'all_original_sources_unchanged':True,'no_truth_in_filter_signature':True,'future_aiding_invariance_test_passed':True,'measured_log_adapter_checks_passed':True,'reference_tone_model_noise_validation_passed':True,'archived_estimator_clean_noise_calibration_passed':False,'regional_convergence_confirmed':False,'operational_confidence_calibrated':False,'hardware_validated':False,'raw_imu_calibrated':False}
(R/'results/verification.json').write_text(json.dumps(result,indent=2))
sources=[P/name for name in ['continuous_kernel.py','continuous_study.py','continuous_extras.py','ppm_waveform.py','check_continuous.py','analyze_continuous.py','verify_continuous.py','replay_navigation_log.py','continuous_animation.py','build_continuous_report.py','audit_ppm_records.py','archived_ppm_estimator.py']]
prov={'map_source':str(__import__('study').SOURCE),'map_sha256':parent['original_sources'][str(__import__('study').SOURCE)],'sources':{str(p):sha(p) for p in sources},'route_input_sha256':sha(R/'routes.npz'),'truth_field_sha256':sha(R/'truth_fields.npz'),'frozen_configuration':config,'verification':result,'excluded_outputs':['aborted_timing','aborted_signal_noise_assumption'],'dependencies':{'python':sys.version,'numpy':np.__version__,'pandas':pd.__version__},'scope':'Simulation revision only. Actual IMU, firmware, field logs and flight validation unavailable.'}
(R/'results/provenance.json').write_text(json.dumps(prov,indent=2));print(json.dumps(result,indent=2))
