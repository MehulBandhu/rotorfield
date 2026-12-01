"""Package verified results and sources; exclude large native/height map caches."""
from pathlib import Path
import zipfile,json,hashlib
P=Path(__file__).resolve().parent;R=P/'ground_velocity_study';v=json.loads((R/'verification.json').read_text());assert v['all_4000_rows_checked']
files={}
for p in R.rglob('*'):
 if p.is_file() and not any(x in p.parts for x in ['tmp','__pycache__']) and p.suffix not in ['.log','.partial','.preproduction']:
  files[str(p.relative_to(P))]=p
for n in ['ground_engine.py','ground_z_engine.py','ground_z_route.py','legacy_route_geometry.py','ground_kernel.py','ground_study.py','ground_launch_calibration.py','ground_numerical_checks.py','ground_high_particle.py','analyze_ground_study.py','build_ground_report.py','finish_ground_study.py','package_ground_study.py','field_kernel.py','destination_engine.py','destination_sensitivity.py','field_operation.py','ppm_waveform.py','continuous_kernel.py','continuous_extras.py','continuous_study.py','stress.py','stress_kernel.py','study.py','realistic_navigation/results/route_manifest.csv','realistic_navigation/results/waveform_calibration.csv','destination_sensitivity/results/all_runs.csv','field_operation/results/frozen_config.json','stress/fields.npz']:
 p=P/n
 if p.exists():files[n]=p
old=Path('/Users/mehulbandhu/Projects/orca-magnav-drive');fl=old/'flights/src/fl'
for p in fl.rglob('*.py'):files['external/fl/'+str(p.relative_to(fl))]=p
for n in ['present/sensor_model.md','present/data/route_display.json','navloop/DECISIONS.md','flights/results/gsi/gsi_info.json','flights/gsi_results/stratified/subres_level.json']:
 p=old/n
 if p.exists():files['external_reference/'+n]=p
manifest=dict(verification=v,native_raster_included=False,prepared_and_height_caches_included=False,files={n:dict(bytes=p.stat().st_size,sha256=hashlib.sha256(p.read_bytes()).hexdigest()) for n,p in sorted(files.items())})
out=P/'ground_velocity_study_package.zip'
with zipfile.ZipFile(out,'w',allowZip64=True) as z:
 for n,p in sorted(files.items()):z.write(p,n,compress_type=zipfile.ZIP_STORED if p.suffix in ['.png','.pdf','.npz'] else zipfile.ZIP_DEFLATED)
 z.writestr('BUNDLE_MANIFEST.json',json.dumps(manifest,indent=2));z.writestr('OPEN_FIRST.txt','Open ground_velocity_study/REPORT.html or GROUND_VELOCITY.pdf. All 5,400 main/launch-conditioned/Z-control flights, numerical checks, learning curves and source are included. Viewing is offline. Full recomputation requires the original native GSI map and prepared/height caches, omitted for size, plus the existing study Python environment. See METHOD.md and RUN.md. This is a capability scenario, not a selected sensor hardware specification or flight validation.\n')
with zipfile.ZipFile(out) as z:assert z.testzip() is None
print('Verified archive',len(files)+2,'files',round(out.stat().st_size/1e6,2),'MB',flush=True)
