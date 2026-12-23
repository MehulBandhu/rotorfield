"""Verify frozen results and publish separate scientific figures; no calibration tuning."""
from pathlib import Path
import ast, hashlib, json, zipfile
import numpy as np
import pandas as pd
from scipy import signal
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.ticker import AutoMinorLocator, MaxNLocator

ROOT=Path(__file__).resolve().parent; O=ROOT/'results'; F=ROOT/'figures'; F.mkdir(exist_ok=True)
FS=20.
def take(path,names):
    tree=ast.parse(path.read_text())
    exec(compile(ast.Module(body=[x for x in tree.body if isinstance(x,ast.FunctionDef) and x.name in names],type_ignores=[]),str(path),'exec'),globals())
take(ROOT.parent/'airborne_tl_study/analyze_airborne_tl.py',['features','fit','filter_band'])
take(ROOT.parent/'calibration_0038/analyze.py',['transform'])
cal38=json.loads((ROOT.parent/'calibration_0038/results/revised_calibration/model.json').read_text())
models=json.loads((O/'flight47_frozen_models.json').read_text())
info=json.loads((O/'flight47_calibration_assessment.json').read_text())
selected=info['selected_residual_model']; e=models[selected]
metrics=pd.read_csv(O/'transfer_metrics.csv'); wins=pd.read_csv(O/'high_lower_motion_windows.csv')
unc=pd.read_csv(O/'ellipsoid47_window_sensitivity.csv')
W=np.array(cal38['parameters']); P=np.array(models['ellipsoid47']['parameters'])
checks=[]; data={}
for n in [44,45,47]:
    raw=pd.read_csv(ROOT/f'input/flight_{n:04d}/mmc5983.csv')
    native=pd.read_csv(O/f'flight_{n}_native.csv')
    assert np.all(np.diff(raw.seq)==1) and np.all(raw.pol.to_numpy()[1:]*raw.pol.to_numpy()[:-1]==-1)
    assert raw[['x','y','z']].ge(0).all().all() and raw[['x','y','z']].lt(2**18).all().all()
    signed=raw.pol.to_numpy()[:,None]*(raw[['x','y','z']].to_numpy()-131072)*6.103515625/1000
    used=2*(len(raw)//2); paired=signed[:used].reshape(-1,2,3).mean(axis=1)
    np.testing.assert_allclose(paired,native[['bx_ut','by_ut','bz_ut']],atol=1e-12)
    z=native[native[['bx_ut','by_ut','bz_ut','discharge_a']].notna().all(axis=1)]
    assert z.t.diff().dropna().max()<.1
    fine=np.arange(np.ceil(z.t.iloc[0]*40),np.floor(z.t.iloc[-1]*40))/40
    vals=np.column_stack([np.interp(fine,z.t,z[c]) for c in ['bx_ut','by_ut','bz_ut','discharge_a']])
    vals=signal.sosfiltfilt(signal.butter(6,8,fs=40,output='sos'),vals,axis=0)[::2]
    t=fine[::2]; v=vals[:,:3]; current=vals[:,3]; vc=(v-W[:3])@transform(W).T
    X,u=features(vc,current); base=np.linalg.norm(vc,axis=1)*1000
    correction=(X[:,:8]-e['reference_feature_mean'])@np.array(e['coefficients'])
    powered=np.linalg.norm((v-P[:3])@transform(P).T,axis=1)*1000
    s=pd.read_csv(O/f'flight_{n}_candidate_series.csv')
    np.testing.assert_allclose(s.t,t,atol=1e-10)
    for name,val in [('ellipsoid38',base),(selected,base-correction),('ellipsoid47',powered)]:
        np.testing.assert_allclose(s[name],val,atol=1e-8)
        for phase in ['height_ge2m','height_ge10m']:
            mask=s.evaluation_mask.to_numpy() & (s.height_m.to_numpy()>= (10 if phase=='height_ge10m' else 2))
            row=metrics[(metrics.flight==n)&(metrics.method==name)&(metrics.phase==phase)].iloc[0]
            np.testing.assert_allclose([val[mask].mean(),val[mask].std(ddof=1)],[row.mean_nt,row.sd_nt],atol=1e-7)
    if n==47:
        train=np.zeros(len(t),bool)
        for lo,hi in info['fit_runs_s']: train|=(t>=lo-1e-8)&(t<hi-1e-8)
        assert train.sum()==1468
        beta,_=fit(filter_band(X[:,:8])[train],filter_band(base)[train],e['ridge'])
        np.testing.assert_allclose(beta,e['coefficients'],atol=1e-6)
        source_x=X;source_train=train
    data[n]=(native,s)
    checks.append(f'Flight {n}: original sequence, polarity and ADC bounds; disjoint-pair vectors; frozen predictions and transfer statistics reproduced.')
assert hashlib.sha256((O/'flight47_frozen_models.json').read_bytes()).hexdigest()==info['frozen_model_sha256']
assert all(x['source_flight']==47 for x in models.values())
assert pd.read_csv(O/'ellipsoid47_bootstrap_status.csv').accepted.all()
checks+=['Selected eight-term coefficient fit reproduced from Flight 47 alone; model hash unchanged.',
         'All 120 powered-ellipsoid block resamples accepted. Flight 46 excluded from fits, predictions and plots.']
(O/'verification.json').write_text(json.dumps({'passed':checks,'limits':['No independent scalar reference, surveyed height or positional truth.','Offline zero-phase filtering; correlated samples, no independent-sample standard error claimed.']},indent=2))

# Save a self-describing package without implying that coefficients are physically unique.
package={'status':'Exploratory frozen candidate; no absolute-field validation', 'source_flight':47,
 'heldout_transfer_flights':[44,45], 'protocol_file':'../CALIBRATION_PROTOCOL.json',
 'input_units':'ADC-paired sensor-frame vectors in microtesla; total output in nT',
 'processing':'Interpolate to 40 Hz, sixth-order 8 Hz Butterworth sosfiltfilt on vector/current, decimate to 20 Hz; offline only.',
 'baseline_38':cal38,'selected_residual_47':e,
 'features':['ux','uy','uz','40*(ux^2-uz^2)','40*(uy^2-uz^2)','80*ux*uy','80*ux*uz','80*uy*uz'],
 'formula':'v38=L38*(v-b38); u=v38/|v38|; F=1000*|v38|-(X-reference_feature_mean) dot coefficients.',
 'gauge':'Mean-zero residual correction on the Flight 47 training features. Field level inherits the Flight 38 determinant-one gain convention.',
 'powered_ellipsoid_47':{'offset_ut':P[:3].tolist(),'matrix':transform(P).tolist(),'radius_ut':float(np.exp(P[8])),
 'formula':'F=1000*|L47*(v-b47)|','gauge':'det(L47)=1; nominal sensor gain retained; independent overall gain unknown.'}}
(O/'calibration_package.json').write_text(json.dumps(package,indent=2))

plt.rcParams.update({'font.family':'sans-serif','font.sans-serif':['Helvetica','Arial','DejaVu Sans'],
 'font.size':9,'axes.labelsize':10,'axes.titlesize':10,'legend.fontsize':8,'axes.linewidth':.8,
 'xtick.direction':'in','ytick.direction':'in','xtick.top':True,'ytick.right':True,
 'svg.fonttype':'none','savefig.facecolor':'white'})
colors={'ellipsoid38':'#777777',selected:'#D55E00','ellipsoid47':'#0072B2'}
labels={'ellipsoid38':'Flight 38 ellipsoid',selected:'Flight 38 + static TL 47','ellipsoid47':'Powered ellipsoid 47'}
plots=[]
def figure(title,ylabel):
    fig,ax=plt.subplots(figsize=(6.4,3.3));ax.set_title(title,loc='left',pad=9)
    ax.set_ylabel(ylabel);ax.xaxis.set_minor_locator(AutoMinorLocator());ax.yaxis.set_minor_locator(AutoMinorLocator())
    ax.tick_params(which='minor',length=2);ax.tick_params(which='major',length=4)
    ax.ticklabel_format(axis='y',style='plain',useOffset=False);return fig,ax
def save(fig,stem,caption):
    fig.tight_layout(pad=1.0)
    for ext in ['png','svg']:fig.savefig(F/f'{stem}.{ext}',dpi=210)
    plt.close(fig);plots.append((stem,caption))
for n,(d,s) in data.items():
    summ=json.loads((O/f'flight_{n}_summary.json').read_text());lo,hi=summ['airborne_span_s']
    fig,ax=figure(f'Flight {n}: projected lidar height','Height (m)')
    ax.plot(d.t,d.height_m,color='#222222',lw=.7);ax.axhline(10,color='#999999',ls=':',lw=.7)
    if n==47:
        for a,b in info['fit_runs_s']:ax.axvspan(a,b,color='#0072B2',alpha=.13,lw=0)
    ax.set_xlabel('Time from recording start (s)');ax.set_xlim(lo-4,hi+4);ax.set_ylim(bottom=0)
    save(fig,f'flight_{n}_height','Vertical projection of downward lidar assuming level ground; no surveyed sensor-height or lever-arm correction.'+(' Blue intervals: exploratory calibration source.' if n==47 else ''))
    fig,ax=figure(f'Flight {n}: corrected total field'+(' (source flight)' if n==47 else ' (held-out flight)'),'Total field (nT)')
    for name in colors:ax.plot(s.t,s[name].where(s.evaluation_mask),c=colors[name],lw=.85,label=labels[name])
    ax.set_xlim(lo,hi);ax.set_xlabel('Time from recording start (s)');ax.legend(frameon=False,loc='best')
    save(fig,f'flight_{n}_corrected','Powered samples at valid projected height at least 2 m. Identical offline 8 Hz vector low-pass, 20 Hz output. No per-flight mean alignment. These are candidate field estimates, not reference errors.')
    r=wins[(wins.flight==n)&(wins.method=='ellipsoid47')].sort_values('height_m',ascending=False).iloc[0]
    fig,ax=figure(f'Flight {n}: {r.start_s:.0f} to {r.end_s:.0f} s, height {r.height_m:.2f} m','Total field (nT)')
    mask=(s.t>=r.start_s)&(s.t<r.end_s)
    native=(d.t>=r.start_s)&(d.t<r.end_s)
    ax.scatter(d.t[native],d.corrected_total_nt[native],s=5,c='#bbbbbb',alpha=.6,label='Flight 38, native paired')
    for name in colors:ax.plot(s.t[mask],s[name][mask],c=colors[name],lw=1,label=labels[name])
    ax.set_xlabel('Time from recording start (s)');ax.set_xlim(r.start_s,r.end_s)
    ax.yaxis.set_major_locator(MaxNLocator(6,integer=True));ax.legend(frameon=False,fontsize=7,loc='best')
    save(fig,f'flight_{n}_high_zoom','Highest 2 s window passing the predeclared relaxed lower-motion screen; selected by telemetry, not field flatness. None of these three windows passes every strict quiet criterion. Gray points retain native paired bandwidth; curves use the common 8 Hz vector filter.')

# Calibration geometry and source-only selection are separate individual figures.
d,s=data[47]
for col,title,ylabel,stem in [('yaw_deg','Flight 47: unwrapped yaw','Yaw (deg)','flight47_calibration_yaw'),
 ('discharge_a','Flight 47: flight current','Discharge current (A)','flight47_calibration_current')]:
    fig,ax=figure(title,ylabel);ax.plot(d.t,d[col],color='#222222',lw=.75)
    for a,b in info['fit_runs_s']:ax.axvspan(a,b,color='#0072B2',alpha=.16,lw=0)
    ax.set_xlim(30,135);ax.set_xlabel('Time from recording start (s)')
    save(fig,stem,'Blue: 73.4 s retained source samples from six overlapping 30 s windows. Height-spread limit relaxed from 0.60 to 1.00 m before fitting; no window passed the strict calibration screen.')

fig,ax=figure('Transfer test: powered samples above 10 m','Within-flight SD (nT)')
for j,name in enumerate(colors):
    vals=[metrics[(metrics.flight==n)&(metrics.phase=='height_ge10m')&(metrics.method==name)].sd_nt.iloc[0] for n in [44,45]]
    ax.bar(np.arange(2)+(j-1)*.24,vals,width=.22,color=colors[name],label=labels[name])
    for i,v in enumerate(vals):ax.text(i+(j-1)*.24,v+.7,f'{v:.1f}',ha='center',va='bottom',fontsize=8)
ax.set_xticks([0,1],['Flight 44\n19.65 s','Flight 45\n55.05 s']);ax.set_ylim(0,72)
ax.legend(frameon=False,loc='upper right');save(fig,'heldout_high_sd','Same samples and bandwidth within each held-out flight. SD includes real field changes and residual interference; lower SD does not prove absolute accuracy. Samples are correlated.')

fig,ax=figure('Highest lower-motion windows: powered ellipsoid 47','Window mean field (nT)')
top=[]
for n in [44,45,47]:
    r=wins[(wins.flight==n)&(wins.method=='ellipsoid47')].sort_values('height_m',ascending=False).iloc[0]
    q=unc[(unc.flight==n)&(unc.start_s==r.start_s)].iloc[0];top.append((r,q))
for i,(r,q) in enumerate(top):
    ax.plot([i,i],[q.conditional_low_nt,q.conditional_high_nt],c='#0072B2',lw=2,label='Conditional calibration interval' if i==0 else None)
    ax.errorbar(i,r.mean_nt,yerr=r.sd_nt,fmt='o',color='#222222',capsize=4,ms=4,label='Mean and within-window SD' if i==0 else None)
ax.set_xticks(range(3),[f'Flight {int(r.flight)}\n{r.start_s:.0f}–{r.end_s:.0f} s, {r.height_m:.2f} m' for r,q in top]);ax.set_xlim(-.45,2.45)
ax.legend(frameon=False,fontsize=8);save(fig,'high_window_uncertainty','Blue: envelope of 2.5–97.5 percentiles from separate 6 s and 12 s source block resampling (120 accepted refits). Black: observed SD, not uncertainty of the mean. Conditional intervals omit absolute gain, environment and other systematic errors. Different windows are not verified co-located; do not pool their means.')

def table(df):return df.to_html(index=False,border=0,float_format=lambda x:f'{x:.2f}')
high=metrics[(metrics.phase=='height_ge10m')&(metrics.method.isin(colors))].copy()
high['method']=high.method.map(labels)
high=high[['flight','is_source','method','duration_s','mean_nt','sd_nt']]
best=pd.DataFrame([{'flight':int(r.flight),'window_s':f'{r.start_s:.0f}–{r.end_s:.0f}', 'height_m':r.height_m,
 'mean_nt':r.mean_nt,'within_window_sd_nt':r.sd_nt,'conditional_low_nt':q.conditional_low_nt,'conditional_high_nt':q.conditional_high_nt} for r,q in top])
best.to_csv(O/'highest_window_summary.csv',index=False)
cv=pd.read_csv(O/'flight47_training_cv.csv')[['model','cv_band_rmse_nt','improvement_pct']]
overview=pd.DataFrame([{'flight':n,'max_projected_height_m':json.loads((O/f'flight_{n}_summary.json').read_text())['lidar_max_projected_vertical_m'],
 'strict_quiet_2s_windows':len(pd.read_csv(O/f'flight_{n}_quiet_windows.csv'))} for n in [44,45,47]])
gallery=''.join(f'<figure id="{stem}"><img src="figures/{stem}.png" alt="{stem}"><figcaption>{caption} <a href="figures/{stem}.svg">SVG</a></figcaption></figure>' for stem,caption in plots)
html='''<!doctype html><html lang="en"><meta charset="utf-8"><meta name="viewport" content="width=device-width, initial-scale=1"><title>Flights 44, 45 and 47 — field processing</title><style>body{font:16px/1.6 Helvetica,Arial,sans-serif;max-width:1000px;margin:45px auto;padding:0 24px;color:#222}h1{font-size:27px}h2{font-size:21px;margin-top:38px}table{border-collapse:collapse;font-size:13px;display:block;overflow:auto}th,td{text-align:right;padding:6px 10px;border-bottom:1px solid #ccc}th{border-top:1px solid #333}figure{margin:35px 0 50px;max-width:850px}img{width:100%}figcaption{font-size:13px;color:#444}a{color:#0072b2}code{font-size:13px}</style><body>
<h1>Flights 44, 45 and 47</h1><p>3 December 2026 · unchanged hardware confirmed by the flight operator · Flight 47: props-on manoeuvres. Flight 46 inventoried only.</p>
<p><b>Flight 47 contains useful exploratory calibration data.</b> Its frozen static residual TL candidate lowers above-10 m scatter from 52.84 to 16.19 nT on Flight 44 and from 14.48 to 13.01 nT on Flight 45. A separately fitted powered ellipsoid gives similar scatter. Neither establishes the absolute Earth field.</p>
<h2>Flight processing</h2>'''+table(overview)+'''
<p>Unmodified ADC logs were reconstructed with disjoint SET/RESET pairs. Available sequences and polarities are continuous; TIMESYNC affine-fit P90 residuals are 0.62–0.73 ms. All three log metadata files mark closure incomplete, so unrecorded tails remain unknown. Projected lidar heights assume level ground and omit the sensor lever arm. The one strict quiet window on Flight 45 (60–62 s) has reported horizontal speed 1.14 m/s; it is not a fixed-position hover.</p>
<h2>Calibration eligibility and model comparison</h2>
<p><b>No 47 window passed the original 0.60 m height-spread gate.</b> A declared exploratory 1.00 m gate, plus pointwise height checks, retained 73.4 s (36.9–51.1, 52.6–75.0, 90.0–120.2 and 120.7–127.3 s). Median current was 19.76 A, yaw span 441°, roll span 33.4° and pitch span 32.4°. These are better powered manoeuvres than the props-off source, but small position/height changes can still mix environmental gradients into the fit.</p>
<p>Source-only blocked comparison used 20 s test bins with 15 s guards and 0.1–0.9 Hz filtered data. The Flight 38 baseline was 109.70 nT band RMSE. The selected model adds only eight static orientation terms after the frozen Flight 38 ellipsoid. Eddy-current or current-dependent extensions did not improve this source score. Full raw TL performed worse. The filtering is offline; whole-record filtering and slow source variation limit independence even with guards.</p>'''+table(cv)+'''
<p>Coefficients and regularisation were frozen before processing the 44/45 transfer tests. A separate powered ellipsoid was also fitted only on 47. Its comparison is not a selection using the same source objective as TL. No per-test-flight offset was fitted. Numerical full rank supports estimation in sampled directions; it does not prove unique physical coefficients.</p>
<h2>Held-out transfer and field levels</h2>'''+table(high)+'''
<p>All values above use the same 8 Hz vector low-pass and 20 Hz output. Standard deviations are within-flight variation, not errors against truth. Flight 47 is the source, so its results are not independent validation. Only 19% of Flight 44 samples above 10 m lie within 5° of sampled source directions; Flight 45 has essentially full coverage. The 44 improvement therefore remains partly an extrapolation test.</p>
<p>The two new candidates differ in high-window field level by about 30–34 nT despite similar scatter. The old 41+42 candidate extrapolates strongly in orientation and was retained only as a diagnostic in the downloadable tables. No absolute gain or environmental correction was imposed to make the flights agree.</p>
<h2>Highest lower-motion windows and uncertainty</h2>'''+table(best)+'''
<p>These are telemetry-selected relaxed windows, not strict quiet hovers. Blue intervals in the uncertainty figure describe calibration resampling conditional on the ellipsoid model, fixed gain convention and available source; they are not total 95% accuracy intervals. The powered ellipsoid means remain sensitive by roughly 50–95 nT either side across source resamples. Averaging more target samples cannot remove this uncertainty. Locations/heights differ and metre-class GPS does not prove identical sampling; the three means must not be combined as one local field value.</p>
<h2>Individual figures</h2>'''+gallery+'''
<h2>Audit and reusable outputs</h2>
<p><a href="CALIBRATION_PROTOCOL.json">Protocol</a> · <a href="inventory.json">Original archive hashes</a> · <a href="results/calibration_package.json">Calibration package and equations</a> · <a href="results/flight47_frozen_models.json">All frozen models</a> · <a href="results/transfer_metrics.csv">All transfer metrics</a> · <a href="results/high_lower_motion_windows.csv">All high windows</a> · <a href="results/verification.json">Verification</a> · <a href="review_bundle.zip">Review bundle</a></p>
<p>Reproduce in order: <code>process_new.py 44</code>, <code>process_new.py 45</code>, <code>process_new.py 47</code>, <code>calibrate_47.py</code>, <code>static47_sensitivity.py</code>, <code>publish_new.py</code>. Python dependencies: NumPy, SciPy, pandas and Matplotlib. Existing raw-processing and static-model source files in the parent study are dependencies; the review bundle includes copies for inspection under dependencies/. Original input logs remain in input/ and are not duplicated in the bundle.</p>
</body></html>'''
(ROOT/'report.html').write_text(html)
index=next(p/'INDEX.html' for p in ROOT.parents if (p/'INDEX.html').exists());text=index.read_text();needle='<section><h2>Flights 44, 45 and 47</h2>'
if needle not in text:
    start=text.index('<section>');text=text[:start]+'''<section><h2>Flights 44, 45 and 47</h2><p><a href="interference_study/flights_0044_0047/report.html">Processed flights, individual figures and powered Flight 47 calibration tests</a> · <a href="interference_study/flights_0044_0047/review_bundle.zip">Review bundle</a></p><p>Source-only 47 calibration, held-out tests on 44 and 45, explicit relaxed height screen, and field-level sensitivity. Flight 46 inventoried only.</p></section>\n'''+text[start:]
    text=text.replace('Reviewed 1 December 2026','Reviewed 3 December 2026');index.write_text(text)
with zipfile.ZipFile(ROOT/'review_bundle.zip','w',zipfile.ZIP_DEFLATED) as z:
    for p in sorted(ROOT.rglob('*')):
        if p.is_file() and p.suffix!='.zip' and not any(a in p.relative_to(ROOT).parts for a in ['input','__pycache__']):z.write(p,p.relative_to(ROOT))
    for p in [ROOT.parent/'flights_0041_0043/analyze.py',ROOT.parent/'calibration_0038/analyze.py',ROOT.parent/'calibration_0038/revised_calibration.py',ROOT.parent/'calibration_0038/results/revised_calibration/model.json',ROOT.parent/'airborne_tl_study/analyze_airborne_tl.py',ROOT.parent/'airborne_tl_study/results/candidate_41_42_model.json']:
        z.write(p,Path('dependencies')/p.relative_to(ROOT.parent))
with zipfile.ZipFile(ROOT/'review_bundle.zip') as z:assert z.testzip() is None
assert len(plots)==13
print('\n'.join(checks));print(f'Published {len(plots)} separate PNG/SVG figures, report and review bundle.');print(best.round(2).to_string(index=False))
