"""Independent numerical reconstruction of the exported pooled candidate."""
from pathlib import Path
import sys
sys.path.insert(0, str(Path(__file__).resolve().parents[2]))
from source_integrity import matches_frozen_source
from pathlib import Path
from zipfile import ZipFile
import json,re,hashlib
import numpy as np
import pandas as pd
ROOT=Path(__file__).resolve().parent;O=ROOT/'results'
package=json.loads((O/'candidate_41_42_model.json').read_text());m=package['tl_residual']
a=np.load(O/'pooled_41_42_training_design.npz');x=a['band_features'];y=a['band_target']
assert set(a['source_flight'])=={41,42}
scale=np.maximum(np.sqrt(np.mean(x*x,axis=0)),1e-10);z=x/scale
beta=np.linalg.solve(z.T@z/len(z)+m['ridge']*np.eye(z.shape[1]),z.T@y/len(z))/scale
assert np.allclose(beta,m['coefficients'],rtol=1e-8,atol=1e-8)
assert np.allclose(a['full_features'].mean(0),m['reference_feature_mean'],atol=1e-9)
met=pd.read_csv(O/'pooled_cross_flight_metrics.csv')
for n in [37,43]:
 d=pd.read_csv(O/f'pooled_41_42_prediction_flight_{n}.csv');xx=np.load(O/f'pooled_41_42_features_flight_{n}.npz')['features']
 pred=d.frozen_ellipsoid_nt.to_numpy()-(xx-np.array(m['reference_feature_mean']))@beta
 assert np.allclose(pred,d.pooled_candidate_nt,rtol=0,atol=1e-8)
 r=met[(met.train_group=='41+42')&(met.model==m['model'])&(met.test_flight==n)].iloc[0]
 mask=d.evaluation_mask
 assert np.isclose(pred[mask].std(ddof=1),r.sd_nt)
 assert np.isclose(d.loc[mask,'frozen_ellipsoid_nt'].std(),r.ellipsoid_sd_nt)
 assert np.isclose((pred[mask]-d.loc[mask,'frozen_ellipsoid_nt']).mean(),r.mean_shift_from_ellipsoid_nt)

sse=0;count=0
for held in [41,42]:
 tr=a['source_flight']!=held;te=~tr
 tx=x[tr];ty=y[tr];sc=np.maximum(np.sqrt(np.mean(tx*tx,axis=0)),1e-10);zz=tx/sc
 b=np.linalg.solve(zz.T@zz/len(zz)+m['ridge']*np.eye(zz.shape[1]),zz.T@ty/len(zz))/sc
 e=y[te]-x[te]@b;sse+=e@e;count+=len(e)
assert np.isclose(np.sqrt(sse/count),m['cv_band_rmse_nt'])
assert np.isclose(np.sqrt(np.mean(y*y)),m['null_ellipsoid_cv_band_rmse_nt'])

summary=json.loads((O/'summary.json').read_text())
for p,h in summary['source_sha256'].items():assert matches_frozen_source(Path(p), h),p
for link in re.findall(r'(?:href|src)="([^"]+)"',(ROOT/'report.html').read_text()):
 if not link.startswith('http'):assert (ROOT/link).exists(),link
with ZipFile(ROOT/'review_bundle.zip') as archive:assert archive.testzip() is None
print('PASS:independent ridge solution,source-flight CV,training reference,heldout predictions/SD/mean shifts,source hashes,report links,archive.')
