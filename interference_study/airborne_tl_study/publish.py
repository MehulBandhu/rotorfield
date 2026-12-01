"""Reviewable results, figures and offline candidate package."""
from pathlib import Path
import json,zipfile
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.ticker import ScalarFormatter

ROOT=Path(__file__).resolve().parent;O=ROOT/'results';F=ROOT/'figures'
s=json.loads((O/'summary.json').read_text());elig=s['telemetry_eligibility']
cv=pd.read_csv(O/'training_cv_summary.csv');m=pd.read_csv(O/'cross_flight_metrics.csv')
pm=pd.read_csv(O/'pooled_cross_flight_metrics.csv');pcv=pd.read_csv(O/'pooled_training_cv.csv')
chosen=json.loads((O/'pooled_selected_models.json').read_text())
selected=[]
for group,model in chosen.items():
    for r in pm[(pm.train_group==group)&(pm.model==model)].to_dict('records'):selected.append(r)
pd.DataFrame(selected).to_csv(O/'pooled_training_selected_transfers.csv',index=False)
coef=pd.read_csv(O/'pooled_selected_coefficients.csv')
coef[coef.train_group=='41+42'].to_csv(O/'candidate_41_42_coefficients.csv',index=False)
model=json.loads((O/'pooled_models.json').read_text())['41+42_residual_TL_full_current']
static=json.loads((ROOT.parent/'calibration_0038/results/revised_calibration/model.json').read_text())
package=dict(status='Exploratory offline analysis candidate, not deployed or verified absolute-field calibration',
    source_flights=[41,42],evaluation_flights_excluded_from_fit=[37,43],
    static_ellipsoid=static,tl_residual=model,features=coef[coef.train_group=='41+42'].feature.tolist(),
    application='Convert native raw vector toµT; frozen ellipsoid vector C*(B−offset); consistent40Hz interpolation,8Hz anti-alias low-pass,20Hz analysis; direction features and3Hz-smoothed tangent derivatives; current features(I−20A)*u. Corrected scalar=norm(calibrated_vector)*1000−(X−training_reference)·beta.',
    uncertainty='Coefficient block-bootstrap intervals are conditional on fixed ridge/model/static baseline; not a Bayesian posterior or total field accuracy.',
    field_level='DC is anchored to zero-mean residual correction on source training windows; it is not independently determined.')
(O/'candidate_41_42_model.json').write_text(json.dumps(package,indent=2))

plt.rcParams.update({'font.family':'Helvetica','font.size':9,'axes.labelsize':10,'legend.fontsize':8,
    'axes.linewidth':.7,'xtick.direction':'in','ytick.direction':'in','xtick.top':True,'ytick.right':True,
    'legend.frameon':False,'svg.fonttype':'none'})
fig,ax=plt.subplots(figsize=(150/25.4,90/25.4));fig.subplots_adjust(left=.16,right=.97,bottom=.19,top=.96)
d=json.loads((O/'identifiability.json').read_text())
for n,c,mark in [(37,'#0072b2','o'),(41,'#d55e00','s'),(42,'#8652a1','^')]:
    r=next(x for x in d if x['train_flight']==n and x['model']=='raw_TL_full')
    ax.semilogy(np.arange(1,17),r['normalized_singular_values'],color=c,marker=mark,ms=3,lw=.9,label=f'Flight {n}')
ax.axhline(.01,c='#888888',ls=':',lw=.7,label='1% reference (heuristic)')
ax.set(xlabel='Standardized design-matrix singular-value index',ylabel='Singular value / largest singular value',xlim=(1,16));ax.set_xticks([1,4,8,12,16]);ax.legend(loc='lower left')
for ext in ['png','svg']:fig.savefig(F/f'full_tl_identifiability.{ext}',dpi=220)
plt.close(fig)

raw=m[(m.train_flight==37)&m.is_heldout&(m.model=='raw_TL_full')&(m.phase=='high_airborne')].sort_values('test_flight')
fig,ax=plt.subplots(figsize=(150/25.4,90/25.4));fig.subplots_adjust(left=.16,right=.97,bottom=.19,top=.96)
x=np.arange(len(raw))
ax.plot(x-.06,raw.ellipsoid_sd_nt,'o',c='#777777',label='Fixed Flight38 ellipsoid')
ax.plot(x+.06,raw.sd_nt,'s',c='#0072b2',label='Full TL candidate trained on37')
for k,r in enumerate(raw.itertuples()):ax.plot([k-.06,k+.06],[r.ellipsoid_sd_nt,r.sd_nt],color='#bbbbbb',lw=.8)
ax.set(xticks=x,xticklabels=[f'Flight {n}' for n in raw.test_flight],ylabel='Observed high-flight standard deviation (nT)',yscale='log',ylim=(50,1800));ax.legend(loc='upper left')
ax.yaxis.set_major_formatter(ScalarFormatter())
for ext in ['png','svg']:fig.savefig(F/f'flight37_full_tl_transfer.{ext}',dpi=220)
plt.close(fig)

pr=pm[(pm.train_group=='41+42')&(pm.model=='residual_TL_full_current')].sort_values('test_flight')
boot=pd.read_csv(O/'pooled_bootstrap_transfer.csv')
fig,ax=plt.subplots(figsize=(150/25.4,90/25.4));fig.subplots_adjust(left=.16,right=.97,bottom=.19,top=.96)
for k,r in enumerate(pr.itertuples()):
    ax.plot(k-.07,r.ellipsoid_sd_nt,'o',c='#777777',label='Fixed Flight38 ellipsoid' if k==0 else None)
    b=boot[(boot.train_group=='41+42')&(boot.test_flight==r.test_flight)].iloc[0]
    lo=min(r.sd_nt,b.conditional_sd_low_nt);hi=max(r.sd_nt,b.conditional_sd_high_nt)
    ax.errorbar(k+.07,r.sd_nt,yerr=[[r.sd_nt-lo],[hi-r.sd_nt]],fmt='s',c='#d55e00',capsize=4,ms=5,
        label='TL + current residual trained on41+42' if k==0 else None)
    ax.annotate(f'{r.ellipsoid_sd_nt:.1f} to {r.sd_nt:.1f}',(k,r.sd_nt),xytext=(0,-23),textcoords='offset points',ha='center',fontsize=8)
ax.set(xticks=np.arange(len(pr)),xticklabels=[f'Flight {n}' for n in pr.test_flight],ylabel='Observed high-flight standard deviation (nT)',ylim=(50,115),xlim=(-.5,1.5));ax.legend(loc='upper right')
for ext in ['png','svg']:fig.savefig(F/f'pooled_candidate_transfer.{ext}',dpi=220)
plt.close(fig)

etable=[]
for r in elig:
    etable.append(dict(Flight=r['flight'],Intervals='; '.join(f'{a:.1f}–{b:.1f}s' for a,b in r['calibration_runs_s']) or 'None',
        Unique_seconds=round(r['unique_calibration_s'],1),Current_A=round(r['median_current_a'],2) if r['median_current_a'] else '—',
        Roll_span_deg=round(r['roll_range_deg'],1) if r['roll_range_deg'] else '—',
        Pitch_span_deg=round(r['pitch_range_deg'],1) if r['pitch_range_deg'] else '—',
        Yaw_span_deg=round(r['yaw_range_deg'],1) if r['yaw_range_deg'] else '—',CV_folds=r['cv_folds']))
et=pd.DataFrame(etable);et.to_csv(O/'eligibility_summary.csv',index=False)
main=pr[['test_flight','ellipsoid_sd_nt','sd_nt','ellipsoid_band_rms_nt','band_rms_nt','mean_shift_from_ellipsoid_nt']]
rawtable=raw[['test_flight','ellipsoid_sd_nt','sd_nt','ellipsoid_band_rms_nt','band_rms_nt']]
links=['window_scan.csv','training_cv_summary.csv','cross_flight_metrics.csv','identifiability.json','models.json',
    'pooled_training_cv.csv','pooled_cross_flight_metrics.csv','pooled_identifiability.json','pooled_selected_models.json',
    'candidate_41_42_coefficients.csv','candidate_41_42_model.json','pooled_bootstrap_transfer.csv','summary.json']
downloads=' · '.join(f'<a href="results/{name}">{name}</a>' for name in links)
figs=''.join(f'<figure><a href="figures/{name}.svg"><img src="figures/{name}.png"></a><figcaption>{caption}</figcaption></figure>' for name,caption in [
    ('flight37_full_tl_transfer','Full-family TL trained only on Flight37, compared on other flights. These are variation statistics, not field-reference errors. Each model uses the same test samples.'),
    ('full_tl_identifiability','Small singular values identify weakly distinguished coefficient combinations. The1% line is a descriptive reference, not a statistical threshold.'),
    ('pooled_candidate_transfer','Residual TL plus total-current terms trained on41+42. Bars:conditional calibration-resampling sensitivity,80draws of6s blocks; excludes static-model and field-reference uncertainty.')])
series=''.join(f'<figure><img src="figures/pooled_41_42_test_{n}.png"><figcaption>Flight{n}, powered readings at projected height≥2m. No test-flight refitting or recentering; gaps remain.</figcaption></figure>' for n in [37,43])
limits=''.join(f'<li>{x}</li>' for x in s['limitations'])
(ROOT/'report.html').write_text(f'''<!doctype html><html lang="en"><meta charset="utf-8"><meta name="viewport" content="width=device-width,initial-scale=1"><title>Powered-flight TL assessment</title>
<style>body{{font:15px/1.55 Helvetica,Arial;max-width:1100px;margin:30px auto;padding:20px;color:#182c39}}table{{border-collapse:collapse;font-size:13px}}td,th{{padding:8px;border-bottom:1px solid #ddd;text-align:left}}figure{{margin:35px 0}}img{{max-width:100%;height:auto}}figcaption,details{{font-size:13px}}a{{color:#0072b2}}</style>
<body><h1>Powered-flight TL: feasibility and cross-flight tests</h1>
<p>Flights37,41,42 contain enough eligible samples for regularized candidate fits. Flight43 does not pass the30s height/position screen and is evaluated as a test flight. Full physical TL coefficients are not confidently identified.</p>
<p><a href="review_bundle.zip">Download review bundle</a> · <a href="PROTOCOL.json">Initial protocol</a> · <a href="POOLED_EXTENSION.json">Retrospective pooled extension</a></p>
<h2>Telemetry-selected calibration data</h2>{et.to_html(index=False)}
<p>30s windows scanned every5s; overlap is deduplicated. Median height≥2m,P10height≥1.5m,heightP90−P10≤0.6m,fully armed andcurrent&gt;12A,median GPSspeed≤0.5m/s,reported radial excursion≤3m andmedian reported GPSuncertainty≤3m. Fitting additionally retains actual projected height≥2m, which trims Flight37's first window to41.1s. These conditions are exploratory and do not establish uniform magnetic background. Flight37 was rebuilt from raw logs with the same timing/range procedure as41–43.</p>
<h2>Flight37 as calibration source</h2>
<p>Full-family raw TL uses3 permanent,5 trace-free induced and8 tangent-derivative terms. Flight37 design condition number≈6517; only11of16 normalized singular values exceed the1%reference. Four time-block validation folds with15s guards select ridge. Full TL validation-band RMSE is71.3nT versus61.1nT for the existing ellipsoid. No added residual model clears the predeclared10%improvement screen.</p>{rawtable.round(1).to_html(index=False)}
<h2>Pooling calibration flights</h2>
<p>The pooled41+42 residual candidate is selected using leave-one-source-flight-out validation:0.1–0.9Hz RMSE36.5→32.6nT. It uses16reduced TL terms plus3current-direction terms after the frozen static calibration, with ridge=1. Other combinations and all candidates remain in the downloadable results; some transfer worse. Pooling37+41+42 does not clear the10%training-validation screen.</p>{main.round(1).to_html(index=False)}
<p>The pooled41+42 model shifts Flight43's mean by−31.8nT relative to the baseline. There is no independent reference to decide whether that shift is correct. Field levels and parameter confidence must not be inferred from the lower scatter.</p>
{figs}{series}
<h2>Parameters and full evidence</h2><p>{downloads}</p>
<p>All comparisons use identical40Hz interpolation,8Hz low-pass and20Hz analysis processing. Reported SD differs from prior native-rate figures for that reason. Band fitting uses0.1–0.9Hz,with3Hz smoothing for derivatives. Direction and scalar target come from the same sensor. Absolute gain and field DC remain unverified; no candidate was deployed.</p>
<p>Source-only training and coefficient freezing are respected. These flights had already been explored; pooled-source choice is retrospective,so the41+42 result needs a fresh independent test. Conditional bootstrap ranges freeze model/ridge and static calibration.</p>
<details><summary>Scientific limitations</summary><ul>{limits}</ul></details></body></html>''')
with zipfile.ZipFile(ROOT/'review_bundle.zip','w',zipfile.ZIP_DEFLATED) as z:
    for p in [ROOT/'report.html',ROOT/'README.txt',ROOT/'PROTOCOL.json',ROOT/'POOLED_EXTENSION.json']+list(ROOT.glob('*.py'))+list(O.glob('*'))+list(F.glob('*')):
        if p.is_file():z.write(p,str(p.relative_to(ROOT)))
print(ROOT/'report.html')
print('PASS:individual graphs,all-model tables,explicit limits,offline candidate parameter package,review bundle.')
