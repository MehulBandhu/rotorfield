"""Offline report, every sensitivity run, sources and provenance; omit large map caches."""
from pathlib import Path
import hashlib,json,zipfile
P=Path(__file__).resolve().parent;R=P/'destination_sensitivity';v=json.loads((R/'verification.json').read_text());assert v['software_checks_passed']
files={}
for p in R.rglob('*'):
 if p.is_file() and not any(x in p.parts for x in ['tmp','__pycache__','before_wind_separation']) and p.suffix not in ['.log','.partial']:
  files[str(p.relative_to(P))]=p
sources=['destination_engine.py','destination_sensitivity.py','analyze_destination_sensitivity.py','destination_checks.py','destination_checks_extended.py','calibrated_destination.py','calibrated_kernel.py','build_destination_report.py','finish_destination_sensitivity.py','package_destination_sensitivity.py','field_kernel.py','field_operation.py','ppm_waveform.py','continuous_kernel.py','continuous_extras.py','continuous_study.py','stress.py','stress_kernel.py','study.py']
for n in sources+['realistic_navigation/results/waveform_calibration.csv','realistic_navigation/results/route_manifest.csv','field_operation/results/all_missions.csv','field_operation/results/frozen_config.json','field_operation/results/provenance.json','stress/fields.npz']:
 p=P/n
 if p.exists():files[n]=p
fl=Path('/Users/mehulbandhu/Projects/orca-magnav-drive/flights/src/fl')
for p in fl.rglob('*.py'):files['external/fl/'+str(p.relative_to(fl))]=p
for n in ['results/gsi/gsi_info.json','gsi_results/stratified/subres_level.json']:
 p=fl.parent.parent/n
 if p.exists():files['external/calibration/'+n]=p
manifest={'verification':v,'native_map_included':False,'prepared_and_height_map_caches_included':False,'files':{n:{'bytes':p.stat().st_size,'sha256':hashlib.sha256(p.read_bytes()).hexdigest()} for n,p in sorted(files.items())}};out=P/'destination_sensitivity_package.zip'
with zipfile.ZipFile(out,'w',allowZip64=True) as z:
 for n,p in sorted(files.items()):z.write(p,n,compress_type=zipfile.ZIP_STORED if p.suffix in ['.png','.pdf','.npz'] else zipfile.ZIP_DEFLATED)
 z.writestr('BUNDLE_MANIFEST.json',json.dumps(manifest,indent=2));z.writestr('OPEN_FIRST.txt','Open destination_sensitivity/REPORT.html or DESTINATION_SENSITIVITY.pdf. All primary sensitivity trials and calibration companion flights are included. Viewing is offline. Full recomputation requires the original GSI raster, prepared/height caches and study Python environment; large map caches are omitted. See METHOD.md and RUN.md. These are scenario results, not hardware validation.\n')
with zipfile.ZipFile(out) as z:assert z.testzip() is None
print('Verified archive',len(files)+2,'files',round(out.stat().st_size/1e6,2),'MB')
