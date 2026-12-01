"""Package figures, normalized replays, raw simulation outputs and source."""
from pathlib import Path
import zipfile,json,hashlib,re,subprocess
P=Path(__file__).resolve().parent;R=P/'visual_audit';out=P/'visual_audit_package.zip'
files=[p for p in R.rglob('*') if p.is_file() and not any(x in p.parts for x in ['tmp','__pycache__'])]
files.extend(P.glob('*.py'));files.extend(P.glob('*.md'))
for name in ['tracking','tracking_set2_dropout','acquisition','stops','continuous_kinematic','results']:
 files.extend(p for p in (P/'stress'/name).rglob('*') if p.is_file())
for name in ['PPM_STRESS_ADDENDUM.pdf','REPORT.html','fields.npz']:
 p=P/'stress'/name
 if p.exists():files.append(p)
# Include the local fl modules imported by these study scripts, preserving their package tree.
fl=Path('/Users/mehulbandhu/Projects/orca-magnav-drive/flights/src/fl')
extra=[p for p in fl.rglob('*.py') if '__pycache__' not in p.parts]
entries={str(p.relative_to(P)):p for p in sorted(set(files))};entries.update({'external/fl/'+str(p.relative_to(fl)):p for p in extra})
manifest={'native_map_included':False,'prepared_map_cache_included':False,'viewing_requires_native_map':False,'full_recomputation_requires_original_map':True,'native_map_source':'/Users/mehulbandhu/Downloads/MAGNETIC/GRIDS/GEOTIFF/TAIL_TMI_GE.tiff','native_map_sha256':'36dfbe0fcd599a43e5354268005a1fa2409db0ce622c01ad77072171dcad7017','files':{n:{'bytes':p.stat().st_size,'sha256':hashlib.sha256(p.read_bytes()).hexdigest()} for n,p in entries.items()}}
with zipfile.ZipFile(out,'w',allowZip64=True) as z:
 for n,p in entries.items():z.write(p,n,compress_type=zipfile.ZIP_STORED if p.suffix in ['.npz','.png','.gif','.pdf'] else zipfile.ZIP_DEFLATED)
 z.writestr('BUNDLE_MANIFEST.json',json.dumps(manifest,indent=2))
 z.writestr('OPEN_FIRST.txt','Open visual_audit/REPORT.html for the offline time slider, or visual_audit/PPM_VISUAL_AUDIT.pdf. All figures and replay data are included. The original native raster and prepared cache are omitted; their path/hash are recorded. Source fl modules are under external/fl. Raw simulation CSV files and study scripts are retained. Full regeneration needs the original map, original calibration files noted in provenance, and a compatible Python scientific environment.\n')
with zipfile.ZipFile(out) as z:assert z.testzip() is None;assert len(z.namelist())==len(entries)+2
# Syntax-check and exercise the viewer's play/seek/end logic without needing a network or browser.
s=(R/'REPORT.html').read_text();js=re.search(r'<script>(.*?)</script>',s,re.S).group(1)
harness="""const elements={};for(const id of ['time','frame','readout','play'])elements[id]={value:0,textContent:'',addEventListener(k,f){this[k]=f;}};global.document={getElementById:id=>elements[id]};let tick;global.setInterval=f=>{tick=f;return 1};global.clearInterval=()=>{};"""
checks="""\nconst assert=require('assert');assert(elements.frame.src.endsWith('frame_00.png'));elements.time.value=40;elements.time.input();assert(elements.frame.src.endsWith('frame_40.png'));assert(elements.readout.textContent.includes('Lite 86, toroid 400'));elements.play.click();assert(Number(elements.time.value)===0);for(let i=0;i<40;i++)tick();assert(Number(elements.time.value)===40);assert(elements.play.textContent==='Play');console.log('Offline viewer seek/play/end checks passed');"""
jsfile=R/'tmp/viewer_check.js';jsfile.write_text(harness+js+checks);subprocess.run(['node',str(jsfile)],check=True)
print(f'Archive verified: {len(entries)+2} files; {out.stat().st_size/1e6:.1f} MB')
