"""Input leakage invariant and the number of distinct online training crop locations."""
import json,numpy as np
from design import R,hidden,CASES
from mp.windows import normalise
rng=np.random.default_rng(811);n=len(np.load(R/'data/train.npz')['corners']);seen=set()
for _ in range(64000):
 seen.add(int(rng.integers(n)));rng.integers(4);rng.random()
z=np.load(R/'data/navigation_windows.npz')['cal'][0].copy();h=hidden(CASES[6],phase=(.2,.7));x,mu,a=normalise(z,~h);altered=z.copy();altered[h]+=10000;x2,mu2,a2=normalise(altered,~h);assert np.array_equal(x,x2);assert np.array_equal(mu,mu2);assert a==a2;assert np.all(x[h]==0)
q=dict(training_presentations=64000,admissible_training_corners=n,unique_sampled_crop_corners=len(seen),hidden_value_perturbation_leaves_features_and_normalization_identical=True,geographical_independence='Unique crops heavily overlap; do not count them as independent maps',architecture_parameters=1490581);(R/'validation/training_audit.json').write_text(json.dumps(q,indent=2));print(q)
