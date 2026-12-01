"""Independent arithmetic checks of final 100-trial tables, by the same author."""
from pathlib import Path
import csv,json,math,statistics

R=Path(__file__).resolve().parent/'stress'
def load(folder):
    result=[];files=sorted((R/folder).glob('trial_*.csv'));assert len(files)==100
    for f in files:
        with open(f) as fp:result.extend(csv.DictReader(fp))
    return result
def quantile(v,p):
    a=sorted(v);x=p*(len(a)-1);k=math.floor(x)
    return a[k]+(x-k)*(a[min(k+1,len(a)-1)]-a[k])

t=load('tracking')+load('tracking_set2_dropout');a=load('acquisition');st=load('stops')+load('continuous_kinematic')
assert len(t)==268800 and len(a)==12800 and len(st)==7200
groups={}
for r in t:
    assert int(r['valid_readings'])<=int(r['attempted_readings'])
    assert float(r['covered'])==float(float(r['error_m'])<=float(r['r95_m']))
    if r['score']=='mission_end':
        assert math.isclose(float(r['distance_km']),10)
        assert math.isclose(float(r['time_s']),10000/float(r['speed']))
        groups.setdefault((r['scenario'],r['case'],float(r['speed'])),[]).append(r)
with open(R/'results/tracking_summary.csv') as fp:sums=list(csv.DictReader(fp))
assert len(sums)==336
for r in sums:
    q=groups[(r['scenario'],r['case'],float(r['speed']))];assert len(q)==100
    vals=[float(x['error_m']) for x in q]
    assert math.isclose(statistics.median(vals),float(r['median_m']),abs_tol=1e-7)
    assert math.isclose(quantile(vals,.95),float(r['p95_m']),abs_tol=1e-7)
for r in st:
    assert math.isclose(float(r['time_s']),10000/float(r['speed']))
    assert float(r['distance_km'])<10
for kind in ['inside','outside']:
    qs=[r for r in a if r['prior']==kind and r['score']=='mission_end'];assert len(qs)==800
result={'tracking_flights':33600,'stop_missions':4800,'continuous_controls':2400,'regional_sequences':1600,'trials_per_reported_case':100,
    'raw_row_counts_valid':True,'deadline_times_valid':True,'dropout_counts_valid':True,'coverage_flags_valid':True,
    'headline_medians_and_p95_recomputed_from_CSV':True,'review':'Separate arithmetic by the same author, not an independent-agent review.'}
(R/'results/verification.json').write_text(json.dumps(result,indent=2));print(json.dumps(result,indent=2))
