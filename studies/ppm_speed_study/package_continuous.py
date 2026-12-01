"""Archive the completed revised simulation, excluding large native map caches."""
from pathlib import Path
import json,hashlib,zipfile
P=Path(__file__).resolve().parent;R=P/'realistic_navigation';out=P/'continuous_navigation_package.zip'
check=json.loads((R/'results/verification.json').read_text());assert check['passed']
files={}
for p in R.rglob('*'):
 if not p.is_file() or any(part in p.parts for part in ['tmp','aborted_timing','aborted_signal_noise_assumption','__pycache__']):continue
 if p.suffix in ['.log','.pid','.partial','.dylib'] or p.name.startswith('z_above_'):continue
 files[str(p.relative_to(P))]=p
for name in ['continuous_kernel.py','continuous_study.py','continuous_extras.py','ppm_waveform.py','check_continuous.py','analyze_continuous.py','verify_continuous.py','build_continuous_report.py','replay_navigation_log.py','continuous_animation.py','package_continuous.py','audit_ppm_records.py','archived_ppm_estimator.py','stress.py','stress_kernel.py','study.py']:
 files[name]=P/name
for name in ['stress/fields.npz','stress/results/provenance.json','STRESS_DECISIONS.md','visual_audit/replays/t000_c0_g1.npz','visual_audit/replays/t000_c2_g1.npz','visual_audit/results/animation_frames.csv']:
 files[name]=P/name
old=Path('/Users/mehulbandhu/Projects/orca-magnav-drive/flights')
for p in (old/'src/fl').rglob('*.py'):files['external/fl/'+str(p.relative_to(old/'src/fl'))]=p
for path in ['results/gsi/gsi_info.json','gsi_results/stratified/subres_level.json']:
 if (old/path).exists():files['external/calibration/'+path]=old/path
manifest={'verification':check,'native_map_included':False,'prepared_map_cache_included':False,'upward_continued_map_caches_included':False,'map_source':'/Users/mehulbandhu/Downloads/MAGNETIC/GRIDS/GEOTIFF/TAIL_TMI_GE.tiff','map_sha256':'36dfbe0fcd599a43e5354268005a1fa2409db0ce622c01ad77072171dcad7017','files':{n:{'bytes':p.stat().st_size,'sha256':hashlib.sha256(p.read_bytes()).hexdigest()} for n,p in sorted(files.items())}}
with zipfile.ZipFile(out,'w',allowZip64=True) as z:
 for n,p in sorted(files.items()):z.write(p,n,compress_type=zipfile.ZIP_STORED if p.suffix in ['.npz','.mp4','.png','.pdf'] else zipfile.ZIP_DEFLATED)
 z.writestr('BUNDLE_MANIFEST.json',json.dumps(manifest,indent=2));z.writestr('OPEN_FIRST.txt','Open realistic_navigation/REPORT.html, or realistic_navigation/CONTINUOUS_NAVIGATION.pdf. The updated 1080p movie is in realistic_navigation/presentation/. Raw runs, figures, source and provenance are included. Native survey/prepared/upward-continuation caches are omitted. Full regeneration needs the original map and study environment or adjusted source paths; viewing results is fully offline. Hardware, actual IMU/firmware and flight validation remain outstanding.\n')
with zipfile.ZipFile(out) as z:assert z.testzip() is None;assert len(z.namelist())==len(files)+2
print(f'{out}: {len(files)+2} entries, {out.stat().st_size/1e6:.1f} MB')
