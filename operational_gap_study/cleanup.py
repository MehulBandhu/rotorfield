"""Delete authorized obsolete outputs; retain unique reproduction sources and a manifest."""
from pathlib import Path
import json,hashlib,zipfile,shutil,datetime
R=Path(__file__).resolve().parent.parent;OUT=R/'operational_gap_study';records=[];targets={}
if (OUT/'CLEANUP_MANIFEST.json').exists():raise SystemExit('Cleanup already recorded; existing dependency archive and retained studies are left intact.')
def add(p,reason):
 p=Path(p)
 if p.exists():
  q=p.resolve();assert q.is_relative_to(R) and q!=R and not q.is_relative_to(OUT);targets[q]=reason
# Material methodological problems are documented in the retained crossover diagnostic report.
add(R/'map_gap_study','Superseded gap experiment: mismatched uncertainty calibration, unpaired development runs and particle-sensitive navigation; latest diagnostic supersedes these reports and caches.')
add(R/'checkerboard_study/nav_study','Superseded navigation experiment using the failed uncertainty scheme. The separate field-reconstruction/training study is retained.')
add(R/'checkerboard_study/results','Regenerable prediction cache; trained best checkpoints, datasets, scores, examples and valid reconstruction report remain.')
for n in ['maps','traces','results','audit','reference_results','reference_audit','oracle_results']:
 add(R/'gap_crossover_study'/n,'Bulk output of the diagnosed uncertainty failure. Consolidated metrics, diagnostic report, figures, inputs, checkpoints and small regression fixtures are retained.')
for p in (R/'ppm_speed_study').rglob('*'):
 if p.is_dir() and p.name in ['before_bandlimit_fix','before_wind_separation']:add(p,'Explicit pre-fix backup superseded by corrected current outputs.')
for p in R.rglob('__pycache__'):
 if not p.is_relative_to(OUT):add(p,'Regenerable Python/Numba compiled cache.')
for p in R.rglob('.DS_Store'):
 if not p.is_relative_to(OUT):add(p,'Finder metadata; unrelated to scientific results.')
add(R/'gap_crossover_study/validation/pdf_review','Regenerable PDF review renders; final diagnostic PDF remains.')
for p in (R/'checkerboard_study/models').glob('last_*.pt'):add(p,'Unused final/overfit snapshot; selected best models and complete training learning curves remain.')
add(R/'gap_crossover_study/models/wide_last.pt','Redundant final snapshot; selected best checkpoint remains.')
# Consolidate only reproduction dependencies missing from current folders, rather than keep large duplicate export bundles.
archive=OUT/'reproduction_dependencies.zip';sources=[];seen=set()
with zipfile.ZipFile(archive,'w',compression=zipfile.ZIP_DEFLATED) as saved:
 for f in sorted(R.rglob('*.zip')):
  if f.is_relative_to(OUT):continue
  with zipfile.ZipFile(f) as z:
   for info in z.infolist():
    if info.is_dir():continue
    current=next((p/info.filename for p in [R,f.parent,f.parent.parent] if (p/info.filename).is_file()),None)
    data=None;need=current is None
    if current is not None and Path(info.filename).suffix in ['.py','.json','.md','.txt','.yaml','.yml']:
     data=z.read(info);need=hashlib.sha256(data).digest()!=hashlib.sha256(current.read_bytes()).digest()
    if need:
     data=z.read(info) if data is None else data;digest=hashlib.sha256(data).hexdigest();member=digest+'/'+Path(info.filename).name
     if digest not in seen:saved.writestr(member,data);seen.add(digest)
     sources.append(dict(old_bundle=str(f.relative_to(R)),old_member=info.filename,retained_member=member,bytes=len(data),sha256=digest))
  add(f,'Obsolete duplicate export bundle; unpacked current study remains and any unique reproduction dependencies were consolidated separately.')
# Parent deletion covers children; no paths outside the explicit workspace can be removed.
selected=[]
for p in sorted(targets,key=lambda x:len(x.parts)):
 if any(p.is_relative_to(parent) for parent in selected):continue
 selected.append(p)
for p in selected:
 files=[q for q in p.rglob('*') if q.is_file()] if p.is_dir() else [p];records.append(dict(path=str(p.relative_to(R)),reason=targets[p],files=len(files),bytes=sum(q.stat().st_size for q in files)))
manifest=dict(date=datetime.datetime.now(datetime.timezone.utc).isoformat(),authorized_by='User: get rid of old files produced in bad/wrong/superseded studies.',deletions=records,total_files=sum(x['files'] for x in records),total_bytes=sum(x['bytes'] for x in records),unique_reproduction_sources=sources,preserved='Original GSI data, actual interference-flight inputs, current PPM studies, selected checkpoints and training evidence, latest crossover diagnostic report and consolidated results; 12 calibration regression fixtures plus representative old traces.')
(OUT/'CLEANUP_MANIFEST.json').write_text(json.dumps(manifest,indent=2))
for p in selected:
 assert p.resolve().is_relative_to(R) and not p.resolve().is_relative_to(OUT)
 shutil.rmtree(p) if p.is_dir() else p.unlink()
manifest['completed']=True;(OUT/'CLEANUP_MANIFEST.json').write_text(json.dumps(manifest,indent=2));print(json.dumps({k:manifest[k] for k in ['total_files','total_bytes','completed']},indent=2));print('Unique reproduction dependency archive bytes',archive.stat().st_size)
(R/'gap_crossover_study/STATUS.txt').write_text('DIAGNOSTIC ONLY: these results document the old map-uncertainty failure, not a physical gap-size limit. Bulk prediction/trajectory caches were removed at user request; consolidated metrics, figures, source, input definitions, selected model and diagnostic report remain. See operational_gap_study for the replacement study and CLEANUP_MANIFEST.json.\n')
(R/'checkerboard_study/CLEANUP_STATUS.txt').write_text('The field-reconstruction/training report and selected models remain valid evidence for that experiment. The superseded navigation sub-study and regenerable prediction cache were removed. Scores, training data, learning curves and examples remain.\n')
