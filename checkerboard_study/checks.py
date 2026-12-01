from pathlib import Path
import json,hashlib
import numpy as np,pandas as pd
from experiment import R,source,split,mask,pack,SIZES
from mp.windows import normalise
D=np.load(R/'data/windows.npz');m=pd.read_csv(R/'windows.csv');labels=split.load()['region']
for row in m.itertuples():
 expected={'train':split.TRAIN,'val':split.VAL,'test':split.TEST}[row.region];assert np.all(labels[row.iy:row.iy+128,row.ix:row.ix+128]==expected)
for tp in SIZES:
 h=mask(tp);assert h.mean()==.5;assert np.array_equal(~h,mask(tp,'complement'))
 if tp>1:assert not np.array_equal(h,mask(tp,'shifted')) and not np.array_equal(~h,mask(tp,'shifted'))
 z=D['train'][0];p=z.copy();p[h]=1e9
 for a,b in zip(normalise(z,~h),normalise(p,~h)):np.testing.assert_array_equal(a,b)
 x,y,h,meta=pack(D['train']);assert len(x)==128 and np.isfinite(x).all() and np.isfinite(y).all();assert (x[:,0][h.astype(bool)]==0).all()
for seed in [711,712]:
 f=R/f'presentations_{seed}.npy'
 if f.exists():assert (np.load(f)>0).all()
p=json.loads((R/'PLAN.json').read_text());assert hashlib.sha256((R/'experiment.py').read_bytes()).hexdigest()==p['source_sha256']
for file,digest in p['data_sources'].items():assert hashlib.sha256(Path(file).read_bytes()).hexdigest()==digest
out=dict(geographic_split_disjoint=True,checkerboards_exactly_half_hidden=True,complement_exact=True,shifted_masks_distinct=True,hidden_poison_input_invariant=True,training_examples=128,train_targets_all_hidden_scored=True,frozen_source_and_inputs_match=True)
(R/'checks.json').write_text(json.dumps(out,indent=2));print(out)
