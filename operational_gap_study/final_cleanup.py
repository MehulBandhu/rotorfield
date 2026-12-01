"""Remove reviewed temporary PDF renders and an unused neural last checkpoint."""
import json,shutil
from pathlib import Path
R=Path(__file__).resolve().parent;P=R.parent;manifest=R/'CLEANUP_MANIFEST.json';d=json.loads(manifest.read_text())
paths=[P/'ppm_speed_study/tmp']+sorted((P/'ppm_speed_study').glob('*/tmp'))+[R/'models/neural_last.pt']
for path in paths:
 if not path.exists():continue
 files=[q for q in path.rglob('*') if q.is_file()] if path.is_dir() else [path]
 record=dict(path=str(path.relative_to(P)),reason='Regenerable PDF review renders/intermediate front matter; final reports and scientific figures retained.' if path.is_dir() else 'Unused final-update model checkpoint; independently selected best checkpoint, training curve and selection metadata retained.',files=len(files),bytes=sum(q.stat().st_size for q in files))
 d['deletions'].append(record)
 if path.is_dir():shutil.rmtree(path)
 else:path.unlink()
d['total_files']=sum(x['files'] for x in d['deletions']);d['total_bytes']=sum(x['bytes'] for x in d['deletions']);manifest.write_text(json.dumps(d,indent=2));print({k:d[k] for k in ['total_files','total_bytes']})
