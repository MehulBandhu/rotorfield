"""Check visual replays against original results and preserve source provenance."""
from pathlib import Path
import sys
sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from source_integrity import matches_frozen_source
from pathlib import Path
import hashlib,json
import numpy as np
import pandas as pd
P=Path(__file__).resolve().parent; R=P/'visual_audit'; S=P/'stress/results'
def sha(p):return hashlib.sha256(Path(p).read_bytes()).hexdigest()
parent=json.loads((S/'provenance.json').read_text())
for group in ['source_sha256','original_sources']:
 for p,h in parent[group].items():assert matches_frozen_source(p, h),(p,'changed')
sel=json.loads((R/'results/selection_checks.json').read_text());assert sel['all_routes_reconstructed_max_m']==0
assert list(sel['routes_per_band'].values())==[4,4,4]
checks={}
for name,n in [('trajectory',72),('posterior',26)]:
 a=pd.read_csv(R/f'results/{name}_checks.csv');assert len(a)==n and a.checkpoints_match.all();checks[name+'_replays_match']=n
worst=0.
for p in (R/'replays').glob('*.npz'):
 with np.load(p) as a:
  w=a['weights'];err=float(np.max(np.abs(w.sum(axis=1,dtype=np.float64)-1)));assert err<1e-5 and np.all(w>=0);worst=max(worst,err)
a=pd.read_csv(R/'results/animation_frames.csv');assert len(a)==82
for case,g in a.groupby('case'):
 assert len(g)==41 and (g.available_readings.diff().dropna()>=0).all()
 assert (g.latest_availability.dropna()<=g.loc[g.latest_availability.notna(),'time_s']+1e-8).all()
assert sorted(a[a.frame==40].available_readings)==[86,400]
e=pd.read_csv(R/'results/all_endpoint_errors.csv');assert len(e)==33600
assert (e.groupby(['case','scenario','speed']).size()==100).all();assert e.error_m.notna().all()
checks.update(source_hashes_unchanged=True,map_sha256=parent['original_sources'][sel['source_map']],routes_reproduced_exactly=12,posterior_max_normalization_error=worst,animation_frames=41,endpoint_errors=33600,all_endpoint_groups_have_100=True)
(R/'results/verification.json').write_text(json.dumps(checks,indent=2))
prov={'parent_provenance':parent,'audit_source_sha256':{str(p):sha(p) for p in [P/'visual_audit.py',P/'audit_figures.py',P/'verify_visual_audit.py',R/'grid_replay.py']},'selection':sel,'no_future_magnetic_measurements':True,'offline_covariance_preprocessing':'Original acquisition covariance amplitude uses map texture over the full candidate relative-path corridor bounds; this replay preserves that offline preprocessing.'}
(R/'results/provenance.json').write_text(json.dumps(prov,indent=2));print(json.dumps(checks,indent=2))
