"""Package the verified operating-scenario results without large survey caches."""
from pathlib import Path
import hashlib,json,zipfile
P=Path(__file__).resolve().parent;R=P/'field_operation';out=P/'field_operation_package.zip';verification=json.loads((R/'results/verification.json').read_text());assert verification['software_and_data_checks_passed']
files={}
for p in R.rglob('*'):
 if not p.is_file() or any(v in p.parts for v in ['tmp','before_bandlimit_fix','__pycache__']):continue
 if p.suffix in ['.log','.pid','.partial'] or p.name.startswith('z_above_'):continue
 files[str(p.relative_to(P))]=p
for name in ['field_operation.py','field_kernel.py','field_convergence.py','check_field_operation.py','analyze_field_operation.py','verify_field_operation.py','build_field_report.py','field_animation.py','finish_field_operation.py','package_field_operation.py','ppm_waveform.py','continuous_kernel.py','continuous_extras.py','continuous_study.py','stress.py','stress_kernel.py','study.py']:
 files[name]=P/name
for name in ['realistic_navigation/results/waveform_calibration.csv','realistic_navigation/results/route_manifest.csv','stress/fields.npz']:
 files[name]=P/name
fl=Path('/Users/mehulbandhu/Projects/orca-magnav-drive/flights/src/fl')
for p in fl.rglob('*.py'):files['external/fl/'+str(p.relative_to(fl))]=p
old=fl.parent.parent
for name in ['results/gsi/gsi_info.json','gsi_results/stratified/subres_level.json']:
 if (old/name).exists():files['external/calibration/'+name]=old/name
manifest={'verification':verification,'native_map_included':False,'prepared_map_cache_included':False,'height_map_caches_included':False,'files':{n:{'bytes':p.stat().st_size,'sha256':hashlib.sha256(p.read_bytes()).hexdigest()} for n,p in sorted(files.items())}}
with zipfile.ZipFile(out,'w',allowZip64=True) as z:
 for n,p in sorted(files.items()):z.write(p,n,compress_type=zipfile.ZIP_STORED if p.suffix in ['.mp4','.png','.pdf','.npz'] else zipfile.ZIP_DEFLATED)
 z.writestr('BUNDLE_MANIFEST.json',json.dumps(manifest,indent=2));z.writestr('OPEN_FIRST.txt','Open field_operation/REPORT.html or field_operation/FIELD_OPERATION.pdf. The 1080p replay is field_operation/presentation/field_navigation.mp4. All raw mission summaries, numerical checks, traces and figures are included. Viewing is offline. Full regeneration needs the original native GSI map and the existing study environment/prepared cache; large map caches are omitted. This is a defined field-use scenario, not hardware or flight validation.\n')
with zipfile.ZipFile(out) as z:assert z.testzip() is None
print('Archive verified:',len(files)+2,'files,',round(out.stat().st_size/1e6,1),'MB')
