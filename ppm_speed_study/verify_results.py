"""Recompute headline tables independently from the saved checkpoint CSVs."""
import json,csv,math,statistics
from pathlib import Path
import numpy as np
R=Path(__file__).resolve().parent
with open(R/'results/tracking.csv') as f:t=list(csv.DictReader(f))
with open(R/'results/acquisition.csv') as f:a=list(csv.DictReader(f))
d=json.loads((R/'results/summary.json').read_text())
assert len(t)==9072 and len(a)==2352
period={'Lite':4.6,'0.5 Hz':2.,'1 Hz':1.,'2 Hz':.5}
for row in d['tracking']:
    q=[r for r in t if r['case']==row['case'] and float(r['speed'])==row['speed'] and float(r['km'])==10]
    values=sorted(float(r['error_m']) for r in q)
    assert len(q)==24
    assert abs(statistics.median(values)-row['median_m'])<1e-4
    j=.95*(len(values)-1);k=int(j);p95=values[k]+(j-k)*(values[min(k+1,len(values)-1)]-values[k])
    assert abs(p95-row['p95_m'])<1e-4
    assert abs(sum(float(r['covered']) for r in q)/24-row['coverage95'])<1e-4
    dt=next(v for key,v in period.items() if key in row['case'])
    assert all(int(r['readings'])==math.floor(10000/row['speed']/dt+1e-9) for r in q)
assert all(r['declared']=='False' for r in a if r['control']=='shuffled')
with np.load(R/'results/posteriors.npz') as p:
    for key in p.files:
        if '_c' in key:
            assert np.all(p[key]>=0)
            assert np.allclose(p[key].sum(axis=1),1)
result={'tracking_rows':len(t),'acquisition_rows':len(a),'headline_medians_and_p95_recomputed':True,
        'reading_counts_match_cycle_budgets':True,'shuffled_fix_count':0,'saved_posteriors_normalized':True,
        'review':'Separate arithmetic implementation by the same author; not an independent-agent review.'}
(R/'results/verification.json').write_text(json.dumps(result,indent=2))
print(json.dumps(result,indent=2))
