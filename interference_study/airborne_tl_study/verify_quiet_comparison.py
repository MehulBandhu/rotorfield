"""Numerical and bookkeeping checks for the shared-window comparison."""
from pathlib import Path
import hashlib,json,re
from zipfile import ZipFile
import numpy as np
import pandas as pd
R=Path(__file__).resolve().parent;P=R/'quiet_comparison'
s=json.loads((P/'summary.json').read_text());rows=pd.read_csv(P/'all_window_methods.csv');w=pd.read_csv(P/'windows.csv')
assert len(rows)==120 and len(w)==15 and not rows.duplicated(['window_id','method']).any()
for path,h in s['source_sha256'].items():assert hashlib.sha256(Path(path).read_bytes()).hexdigest()==h
# Existing frozen prediction exports are independent of this new comparison.
for n in [37,43]:
 d=pd.read_csv(R/f'results/pooled_41_42_prediction_flight_{n}.csv')
 for a in rows[(rows.flight==n)&(rows.method=='pooled4142')].itertuples():
  v=d.loc[d.t.between(a.start_s,a.end_s,inclusive='left'),'pooled_candidate_nt']
  assert len(v)==a.n and abs(v.mean()-a.mean_nt)<1e-8 and abs(v.std()-a.sd_nt)<1e-8
 for a in rows[(rows.flight==n)&(rows.method=='ellipsoid38')].itertuples():
  v=d.loc[d.t.between(a.start_s,a.end_s,inclusive='left'),'frozen_ellipsoid_nt']
  assert abs(v.mean()-a.mean_nt)<1e-8 and abs(v.std()-a.sd_nt)<1e-8
raw=pd.read_csv(P/'raw_tl37_dc_gauge.csv')
for a in raw.itertuples():
 r=rows[(rows.window_id==a.window_id)&(rows.method=='rawtl37_anchored')].iloc[0]
 assert np.isclose(a.unanchored_raw_TL37_mean_nt-a.source_anchor_nt,a.training_only_anchored_mean_nt)
 assert abs(r.mean_nt-a.training_only_anchored_mean_nt)<1e-8 and abs(r.sd_nt-a.sd_nt)<1e-8
# Source-flight reuse, percentile envelopes and geometry screens are explicit.
for method,info in s['methods'].items():
 z=rows[rows.method==method]
 assert (z.source_flight_used==z.flight.isin(info['powered_source_flights'])).all()
 a=np.load(P/f'sensitivity_{method}.npz');assert a['means_nt'].shape==(300,15)
 for j,key in enumerate(a['window_id']):
  lohi=[np.percentile(a['means_nt'][a['block_seconds']==b,j],[2.5,97.5]) for b in [6,12]]
  row=z[z.window_id==key].iloc[0]
  assert np.isclose(row.conditional_low_nt,min(q[0] for q in lohi)) and np.isclose(row.conditional_high_nt,max(q[1] for q in lohi))
near=pd.read_csv(P/'nearby_cross_flight_differences.csv');assert len(near)==32
assert near.horizontal_m.max()<=1 and near.height_difference_m.max()<=.25
for link in re.findall(r'(?:src|href)="([^"]+)"',(P/'index.html').read_text()):
 if not link.startswith('http'):assert (P/link).exists(),link
with ZipFile(P/'quiet_comparison.zip') as z:assert z.testzip() is None
print('PASS:all120rows and15windows;frozen predictions,rawTL anchor,source exposure,all300draw percentile envelopes,geometry,hashes,links,ZIP.')
