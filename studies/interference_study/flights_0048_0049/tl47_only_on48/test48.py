"""Apply a frozen47-only calibration to48; existing38+47 is a comparison only."""
from pathlib import Path
import hashlib,json,zipfile
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.ticker import AutoMinorLocator
from fit47 import feature_native,transform

ROOT=Path(__file__).resolve().parent;O=ROOT/'results';F=ROOT/'figures';F.mkdir(exist_ok=True)
modelpath=O/'frozen_47_only_models.json';frozen_hash=hashlib.sha256(modelpath.read_bytes()).hexdigest()
record=json.loads((O/'freeze_record.json').read_text());assert record['sha256']==frozen_hash and not record['read_flight48']
m=json.loads(modelpath.read_text());assert m['fit_only_47'] and m['source_flight']==47
selected=m['source_only_selected_method'];assert selected=='ellipsoid47_TL8'
# All source fitting has finished and is hash-frozen before the target is loaded here.
target=ROOT.parent/'results/flight_48_calibrated_native.csv';target_hash=hashlib.sha256(target.read_bytes()).hexdigest()
d=pd.read_csv(target);t=d.t.to_numpy();v=d[['bx_ut','by_ut','bz_ut']].to_numpy();w=np.array(m['ellipsoid_parameters'])
yr,Xr=feature_native(t,v);ye,Xe=feature_native(t,transform(v,w))
curves={'existing38_TL47':d.field_tl47_nt.to_numpy(),'ellipsoid47':ye}
for name,e in m['models'].items():
    y,X=(yr,Xr) if e['kind']=='raw' else (ye,Xe)
    curves[name]=y-(X[:,:e['terms']]-np.array(e['reference_feature_mean']))@np.array(e['coefficients'])-e['source47_anchor_nt']
assert all(np.isfinite(y).all() for y in curves.values())
series=d[['t','height_m','armed','discharge_a','in_flight_span']].copy()
for name,y in curves.items():series[name]=y
series.to_csv(O/'flight48_all_methods_native.csv',index=False)
checks=pd.read_csv(ROOT.parent/'results/flight_48_window_checks.csv')
second=checks[(checks.start_s>=140)&(checks.height_m>=20)].sort_values('threshold_ratio').iloc[0]
windows=[(106.,108.,'First high candidate'),(138.,140.,'Passing low hover'),(float(second.start_s),float(second.end_s),'Second high candidate')]
rows=[]
for lo,hi,tag in windows:
    mask=d.t.between(lo,hi,inclusive='left');q=checks[checks.start_s==lo].iloc[0]
    assert len(d[mask])>=65
    for name,y in curves.items():
        rows.append(dict(window=tag,start_s=lo,end_s=hi,height_m=float(d.loc[mask,'height_m'].median()),method=name,
            mean_nt=float(y[mask].mean()),sd_nt=float(y[mask].std(ddof=1)),n=int(mask.sum()),
            passes_relaxed=bool(q.passes_relaxed),failed=q.failed if isinstance(q.failed,str) else ''))
stats=pd.DataFrame(rows);stats.to_csv(O/'flight48_window_comparison.csv',index=False)
high=(d.in_flight_span)&(d.armed==1)&(d.discharge_a>12)&(d.height_m>=20)
pd.DataFrame([dict(method=k,n=int(high.sum()),mean_nt=float(y[high].mean()),sd_nt=float(y[high].std(ddof=1)),
    interpretation='All powered samples>=20m, includes moving/height changes; SD is not reference error.') for k,y in curves.items()]).to_csv(O/'flight48_above20m_descriptive.csv',index=False)

def aggregate(frame):
    rows=[]
    for k,s in frame.groupby(np.floor(frame.t).astype(int)):
        if len(s)<25 or s.t.max()-s.t.min()<.9 or s.t.diff().max()>.1:continue
        rows.append({'t':k+.5,'start_s':k,'height_m':s.height_m.median(),'n':len(s),**{name:float(s[name].mean()) for name in curves}})
    return pd.DataFrame(rows)
lo,hi=json.loads((ROOT.parent/'results/flight_48_summary.json').read_text())['airborne_span_s']
span=d.t.between(lo,hi,inclusive='left');bins=aggregate(series[span]);bins.to_csv(O/'flight48_all_methods_1s.csv',index=False)
kept=series[span&np.floor(series.t).isin(bins.start_s)]
for name in curves:np.testing.assert_allclose(np.average(bins[name],weights=bins.n),kept[name].mean(),atol=1e-8)

plt.rcParams.update({'font.family':'sans-serif','font.sans-serif':['Helvetica','Arial','DejaVu Sans'],'font.size':9,
    'axes.labelsize':10,'axes.titlesize':10,'axes.linewidth':.8,'xtick.direction':'in','ytick.direction':'in','xtick.top':True,'ytick.right':True,'svg.fonttype':'none'})
blue='#0072B2';orange='#D55E00';purple='#AA4499';green='#009E73'
labels={'existing38_TL47':'Existing: Flight 38 + TL47','ellipsoid47': '47-only ellipsoid',
    'ellipsoid47_TL8':'47-only ellipsoid + static TL','ellipsoid47_TL16':'47-only ellipsoid + full TL',
    'raw_TL8':'Direct static TL47','raw_TL16':'Direct full TL47'}
def style(ax):
    ax.xaxis.set_minor_locator(AutoMinorLocator());ax.yaxis.set_minor_locator(AutoMinorLocator());ax.ticklabel_format(axis='y',style='plain',useOffset=False)
def save(fig,name):
    for ext in ['png','svg']:fig.savefig(F/f'{name}.{ext}',dpi=220)
    plt.close(fig)

fig,axs=plt.subplots(3,1,sharex=True,figsize=(8,6.2),gridspec_kw={'height_ratios':[2,1,1],'hspace':.12})
for name,c in [('existing38_TL47',blue),(selected,orange)]:axs[0].plot(bins.t,bins[name],c=c,lw=.85,label=labels[name])
axs[0].set_title('Flight 48: Flight 47-only calibration transfer',loc='left',pad=10);axs[0].set_ylabel('Total field (nT)');axs[0].legend(frameon=False,fontsize=8)
axs[1].plot(bins.t,bins[selected]-bins.existing38_TL47,c=orange,lw=.85);axs[1].axhline(0,c='#999999',lw=.6)
axs[1].set_ylabel('47-only − existing\n(nT)')
axs[2].plot(d.t,d.height_m,c='#444444',lw=.75);axs[2].set_ylabel('Clearance (m)');axs[2].set_xlabel('Time from recording start (s)')
for ax in axs:
    ax.set_xlim(lo,hi);style(ax);ax.axvspan(106,108,color='#999999',alpha=.12,lw=0)
fig.subplots_adjust(left=.13,right=.98,bottom=.1,top=.94);save(fig,'flight48_transfer_time_height')

fig,ax=plt.subplots(figsize=(7.4,4))
for name,c in [('existing38_TL47',blue),(selected,orange)]:
    ok=bins.height_m>=.5;ax.scatter(bins.loc[ok,'height_m'],bins.loc[ok,name],c=c,s=15,alpha=.55,label=labels[name])
ax.set_title('Flight 48: height dependence under both calibrations',loc='left',pad=10);ax.set_xlabel('Projected clearance above terrace (m)');ax.set_ylabel('Total field (nT)');ax.set_xlim(.4,25)
style(ax);ax.legend(frameon=False,fontsize=8);fig.tight_layout(pad=1);save(fig,'flight48_transfer_field_height')

mask=d.t.between(106,108,inclusive='left');fig,ax=plt.subplots(figsize=(7.4,3.6))
for name,c in [('existing38_TL47',blue),(selected,orange)]:
    ax.plot(t[mask],curves[name][mask],'o-',c=c,lw=.6,ms=2.4,label=labels[name])
ax.set_title('Flight 48, 106–108 s: high candidate (hover screen failed)',loc='left',pad=10);ax.set_xlabel('Time from recording start (s)');ax.set_ylabel('Total field (nT)');ax.set_xlim(106,108)
style(ax);ax.legend(frameon=False,fontsize=8);fig.tight_layout(pad=1);save(fig,'flight48_high_window_comparison')

fig,ax=plt.subplots(figsize=(7.4,3.8))
for name,c in [(selected,orange),('raw_TL8',green),('raw_TL16',purple)]:
    ax.plot(t[mask],curves[name][mask],c=c,lw=.85,label=labels[name])
ax.set_title('Direct TL versus sensor calibration + TL: same high window',loc='left',pad=10);ax.set_xlabel('Time from recording start (s)');ax.set_ylabel('Source-referenced total (nT)');ax.set_xlim(106,108)
style(ax);ax.legend(frameon=False,fontsize=8);fig.tight_layout(pad=1);save(fig,'flight48_direct_tl_check')

assert hashlib.sha256(modelpath.read_bytes()).hexdigest()==frozen_hash
assert hashlib.sha256(target.read_bytes()).hexdigest()==target_hash
assert hashlib.sha256(Path(m['source_path']).read_bytes()).hexdigest()==m['source_sha256']
result={'source':47,'target':48,'model_sha256_before_target':frozen_hash,'model_sha256_after_target':frozen_hash,
    'target_native_sha256_unchanged':target_hash,'source_only_selected':selected,'source_only_cv_file':'source47_cv.csv',
    'new_fit_uses38':False,'target_fit_or_offset_adjustment':False,'windows':windows,
    'absolute_accuracy_verified':False,'note':'Flight48 was previously inspected, but its data did not enter this fit, penalty selection or source DC convention. Exploratory transfer check, not a new blinded field validation.'}
(O/'assessment.json').write_text(json.dumps(result,indent=2))

cv=pd.read_csv(O/'source47_cv.csv');show=stats[stats.start_s==106][['method','mean_nt','sd_nt']].copy();show['method']=show.method.map(labels)
parts=['''<!doctype html><html lang="en"><meta charset="utf-8"><meta name="viewport" content="width=device-width,initial-scale=1"><title>47-only calibration on48</title>
<style>body{font:16px/1.6 Helvetica,Arial,sans-serif;max-width:980px;margin:45px auto;padding:0 24px;color:#222}h1{font-size:27px}h2{font-size:21px}table{border-collapse:collapse;font-size:13px;display:block;overflow:auto}td,th{padding:7px 10px;border-bottom:1px solid #ccc;text-align:right}figure{margin:35px 0;max-width:880px}img{width:100%}figcaption{font-size:13px;color:#444}a{color:#0072b2}</style><body>
<h1>Flight47-only calibration → Flight48</h1><p>3 December 2026. The new fits use Flight47 raw paired vectors only. Flight38 coefficients and field levels are excluded. Flight48 is loaded after the source models are frozen; the old38+47 result is read only as a comparison.</p>
<p><b>The47-only ellipsoid + eight-term static TL transfers closely to the existing correction.</b> At106–108s, it gives41,685.4nT with20.6nT sampleSD, versus41,664.2nT with21.1nT for the existing38+47 correction. Direct raw TL is much less stable. Removing38 from the calibration does not remove the field-height trend.</p>
<p>This high window still fails the existing yaw and GPS-speed screen. Calibration changes do not make it a qualified quiet hover. All totals are provisional under the nominal sensor gain convention.</p><h2>Same high interval:106–108s,23.75m</h2>''',
show.to_html(index=False,border=0,float_format=lambda x:f'{x:,.2f}')]
captions={'flight48_transfer_time_height':'Non-overlapping1s means of native scalar field, the difference between new and existing corrections, and lidar clearance. Shading marks106–108s. No target mean alignment or height correction.',
    'flight48_transfer_field_height':'Both models retain a similar rise with terrace clearance. All complete1s bins above0.5m, including moving portions; this is not a quiet-only environmental-field estimate.',
    'flight48_high_window_comparison':'All native disjoint pairs in the same failed-screen high candidate. The small mean difference is not proof of absolute accuracy; the two methods share data, model assumptions and nominal overall gain.',
    'flight48_direct_tl_check':'Direct raw TL fitted on47 only. Its otherwise-undetermined DC level is anchored once to the47-only ellipsoid source training mean. No offset is fitted to48. FullTL adds eight rate-dependent terms to the eight static terms.'}
for stem,caption in captions.items():parts.append(f'<figure><a href="figures/{stem}.svg"><img src="figures/{stem}.png" alt="{stem}"></a><figcaption>{caption}</figcaption></figure>')
parts+=['<h2>Source47 fitting and checks</h2>',cv.to_html(index=False,border=0,float_format=lambda x:f'{x:.6g}'),
'<p>Reused the pre-existing telemetry-selected47 fitting runs:36.9–51.1,52.6–75.0,90.0–120.2 and120.7–127.3s (73.4s;3,106native paired vectors). The original strict0.6m source height-spread gate passed none; these runs use the previously disclosed exploratory1.0m gate. They are not certified constant-field manoeuvres.</p>',
'<p>A new static ellipsoid is fitted to native47 vectors with det(L)=1, preserving nominal overall gain. Direct8/16-term TL and residual8/16-term TL after this ellipsoid are fitted only on47. Scalar magnitudes are computed before resampling/filtering, avoiding false magnitude dips caused by averaging rotating vectors. Rate terms use3Hz smoothed unit-vector derivatives.</p>',
'<p>Source-only20s blocked CV has15s guards and five folds. The nonlinear ellipsoid is re-fitted inside each fold before fitting its residual TL. Ridge candidates are0,10⁻⁶,10⁻⁴,0.01,0.1,1,10,100. The eight-term residual model is selected using47-only bandRMSE:18.34nT versus28.08nT for fullTL and74.68nT for the ellipsoid alone. These internal tuning scores are not independently measured field errors. Offline whole-record filtering limits perfect fold isolation despite guards.</p>',
'<p>TL does not independently identify the constant field level. Residual corrections are mean-zero on47 native fitting samples. Direct rawTL borrows its fixed DC convention solely from the47 ellipsoid training mean,41,882.2nT. It does not use38,48 or IGRF. Agreement of corrected means cannot establish independent absolute accuracy.</p>',
'<p>SD is native sample scatter, not a confidence interval or absolute error. No parameter bootstrap was run for this new comparison. Common gain error, environment/height variation in47, finite attitude coverage, temporal field changes and model error remain.48was already inspected in earlier work, so this is a new source-only fit and exploratory transfer check, not a blinded new-flight validation. Existing calibration outputs are preserved.</p>',
'<p><a href="results/flight48_window_comparison.csv">All window/method values</a> · <a href="results/flight48_all_methods_native.csv">Native predictions</a> · <a href="results/flight48_all_methods_1s.csv">Scalar means</a> · <a href="results/frozen_47_only_models.json">New47-only parameters</a> · <a href="results/source47_cv.csv">Source-only CV</a> · <a href="PROTOCOL.json">Protocol</a> · <a href="results/assessment.json">Fit/test audit</a> · <a href="review_bundle.zip">Review bundle</a></p></body></html>']
(ROOT/'index.html').write_text('\n'.join(parts))
with zipfile.ZipFile(ROOT/'review_bundle.zip','w',zipfile.ZIP_DEFLATED) as z:
    for path in [ROOT/'index.html',ROOT/'PROTOCOL.json',ROOT/'fit47.py',ROOT/'test48.py',*O.glob('*'),*F.glob('*')]:
        if path.is_file():z.write(path,path.relative_to(ROOT))
with zipfile.ZipFile(ROOT/'review_bundle.zip') as z:assert z.testzip() is None
print(stats.round(3).to_string(index=False),flush=True)
print('PASS: source47-only fit frozen before target load, no38data in new calibration, no48fit/offset, scalar averages verified, source and target preserved.',flush=True)
