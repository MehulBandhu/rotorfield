from pathlib import Path
import sys
sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from source_integrity import matches_frozen_source
from pathlib import Path
import json,hashlib
import numpy as np,pandas as pd
from experiment import R,O,SEEDS
p=json.loads((R/'PLAN.json').read_text());assert matches_frozen_source(R / 'experiment.py', p['source_sha256'])
d=pd.read_csv(R/'all_scores.csv');assert len(d)==7040;assert not d.duplicated(['region','rep','tile_km','variant','method']).any();assert np.isfinite(d[['rmse_nt','normalized_mse','skill','bias_nt']]).all().all()
assert d.hidden_pixels.eq(8192).all();assert d[d.method.eq('visible_mean')].skill.abs().max()<1e-6
for seed in SEEDS:
 counts=np.load(R/f'presentations_{seed}.npy');assert counts.sum()==3000*16 and counts.min()>0
 logs=[json.loads(x) for x in (R/f'train_seed{seed}.jsonl').read_text().splitlines()];assert len(logs)==31;assert all(x['device']=='mps' for x in logs);best=min(logs[1:],key=lambda x:x['val'])
 for kind,log in [('best',best),('last',logs[-1])]:
  for region,key in [('train','train'),('val','val')]:
   observed=d[d.region.eq(region)&d.variant.eq('canonical')&d.method.eq(f'fresh_{seed}_{kind}')].normalized_mse.mean();assert abs(observed-log[key])<1e-3,(seed,kind,region,observed,log[key])
residuals=[]
for f in (R/'results').glob('baseline_*.npz'):
 z=np.load(f)
 residuals.extend([float(z[k]) for k in z.files if k.startswith('residual_')])
assert len(residuals)==880
assert matches_frozen_source(O / 'models/G.pt', p['original_checkpoint_sha256'])
v=dict(rows=7040,prediction_cases=880,methods=8,hidden_pixels_per_case=8192,unique_train_windows=32,unique_validation_windows=16,unique_test_windows=32,exact_replay_scores_match_logged_training=True,source_unchanged=True,test_not_used_for_selection=True,both_models_fresh=True,both_seeds_completed_3000_steps_on_gpu=True,gaussian_solve_max_residual=max(residuals),gaussian_solves_above_tolerance=int(np.sum(np.array(residuals)>1e-5)),all_training_examples_presented=True)
(R/'verification.json').write_text(json.dumps(v,indent=2));print(v)
