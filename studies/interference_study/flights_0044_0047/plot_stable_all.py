"""One frozen calibration, telemetry-selected intervals, separate scientific figures."""
from pathlib import Path
import hashlib,json
import numpy as np
import pandas as pd
from scipy import signal
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.ticker import AutoMinorLocator,MaxNLocator

ROOT=Path(__file__).resolve().parent; O=ROOT/'stable_all';O.mkdir(exist_ok=True)
R=ROOT/'results'; package=json.loads((R/'calibration_package.json').read_text())
e=package['selected_residual_47']; b=np.array(package['baseline_38']['offset_ut']);L=np.array(package['baseline_38']['matrix'])
modelhash=hashlib.sha256((R/'flight47_frozen_models.json').read_bytes()).hexdigest()
cols=['gyro_rms_deg_s','roll_sd_deg','pitch_sd_deg','yaw_sd_deg','current_sd_a','height_p90_p10_m','gps_speed_m_s']
limits=np.array([20,2.5,2.5,3,.8,.2,.35]); rows=[]; allwindows=[]
plt.rcParams.update({'font.family':'sans-serif','font.sans-serif':['Helvetica','Arial','DejaVu Sans'],'font.size':9,
 'axes.labelsize':10,'axes.titlesize':10,'axes.linewidth':.8,'xtick.direction':'in','ytick.direction':'in',
 'xtick.top':True,'ytick.right':True,'svg.fonttype':'none'})
for n in [44,45,46,47]:
 d=pd.read_csv(R/f'flight_{n}_native.csv')
 z=d[d[['bx_ut','by_ut','bz_ut','discharge_a']].notna().all(axis=1)]
 assert z.t.diff().dropna().max()<.1
 fine=np.arange(np.ceil(z.t.iloc[0]*40),np.floor(z.t.iloc[-1]*40))/40
 v=np.column_stack([np.interp(fine,z.t,z[c]) for c in ['bx_ut','by_ut','bz_ut']])
 v=signal.sosfiltfilt(signal.butter(6,8,fs=40,output='sos'),v,axis=0)[::2]; t=fine[::2]
 vc=(v-b)@L.T; u=vc/np.linalg.norm(vc,axis=1)[:,None];x,y,zv=u.T
 X=np.column_stack([u,40*(x*x-zv*zv),40*(y*y-zv*zv),80*x*y,80*x*zv,80*y*zv])
 val=1000*np.linalg.norm(vc,axis=1)-(X-e['reference_feature_mean'])@np.array(e['coefficients'])
 if n!=46:
  previous=pd.read_csv(R/f'flight_{n}_candidate_series.csv')
  np.testing.assert_allclose(val,previous[e['model']],atol=1e-7)
 pd.DataFrame({'t':t,'corrected_total_nt':val}).to_csv(O/f'flight_{n}_corrected_series.csv',index=False)
 q=pd.read_csv(R/f'flight_{n}_quiet_selection.csv'); ratios=q[cols]/limits
 q['motion_score']=ratios.max(axis=1); q['telemetry_complete']=q[cols].notna().all(axis=1)
 # Existing relaxed gates plus complete powered native telemetry; no magnetic values used.
 q['powered_valid']=False
 for i,r in q.iterrows():
  s=d[d.t.between(r.start_s,r.end_s,inclusive='left')]
  q.loc[i,'powered_valid']=bool(len(s)>=65 and s[['armed','discharge_a','roll_deg','pitch_deg','yaw_deg','gyro_norm_deg_s','height_m','gps_speed_m_s']].notna().all().all()
    and (s.armed==1).all() and (s.discharge_a>12).all() and s.in_flight_span.all())
 base=q[(q.height_m>=2)&(q.range_valid_fraction>=.9)&q.telemetry_complete&q.powered_valid].copy()
 good=base[base.motion_score<=1].copy(); q['passes_lower_motion']=q.index.isin(good.index)
 allwindows.append(q)
 runs=[]
 for r in good.sort_values('start_s').itertuples():
  if runs and abs(r.start_s-runs[-1][1])<1e-6:runs[-1][1]=r.end_s
  else:runs.append([r.start_s,r.end_s])
 if runs:
  lo,hi=max(runs,key=lambda r:(r[1]-r[0],float(d.loc[d.t.between(*r,inclusive='left'),'height_m'].median())))
  status='Passes relaxed lower-motion screen'; failed=''
 else:
  assert len(base),'No valid powered interval with sufficient height/telemetry.'
  r=base.sort_values(['motion_score','height_m'],ascending=[True,False]).iloc[0];lo,hi=r.start_s,r.end_s
  failed=', '.join(f'{c}={r[c]:.2f} > {lim:g}' for c,lim in zip(cols,limits) if r[c]>lim)
  status='Closest candidate; fails lower-motion screen'
 s=d[d.t.between(lo,hi,inclusive='left')];m=(t>=lo)&(t<hi);vals=val[m]
 assert len(vals)==round((hi-lo)*20) and np.isfinite(vals).all()
 row=dict(flight=n,start_s=lo,end_s=hi,duration_s=hi-lo,height_m=float(s.height_m.median()),mean_nt=float(vals.mean()),sd_nt=float(vals.std(ddof=1)),
  min_nt=float(vals.min()),max_nt=float(vals.max()),n=len(vals),status=status,failed=failed,
  is_source_flight=n==47,overlaps_calibration_samples=bool(n==47 and any(lo<b1 and hi>a1 for a1,b1 in json.loads((R/'flight47_calibration_assessment.json').read_text())['fit_runs_s'])))
 rows.append(row)
 pd.DataFrame({'t':t[m],'corrected_total_nt':vals}).to_csv(O/f'flight_{n}_selected.csv',index=False)
 fig,ax=plt.subplots(figsize=(6.4,3.1));ax.plot(t[m],vals,'o-',c='#0072B2',ms=2.3,lw=.7)
 ax.axhline(row['mean_nt'],color='#222222',lw=.75,ls='--')
 ax.axhspan(row['mean_nt']-row['sd_nt'],row['mean_nt']+row['sd_nt'],color='#0072B2',alpha=.07,lw=0)
 title=f'Flight {n}: {lo:.0f}–{hi:.0f} s, height {row["height_m"]:.2f} m'
 if n==46:title+=' (screen failed)'
 ax.set_title(title,loc='left',pad=9);ax.set_xlabel('Time from recording start (s)');ax.set_ylabel('Corrected total field (nT)')
 ax.text(.98,.96,f'Mean {row["mean_nt"]:,.1f} nT; SD {row["sd_nt"]:.1f} nT',transform=ax.transAxes,ha='right',va='top',fontsize=8,
  bbox=dict(facecolor='white',edgecolor='none',alpha=.9,pad=2))
 ax.set_xlim(lo,hi); span=max(float(np.ptp(vals)),20);ax.set_ylim(vals.min()-.1*span,vals.max()+.23*span)
 ax.yaxis.set_major_locator(MaxNLocator(6,integer=True));ax.ticklabel_format(axis='y',style='plain',useOffset=False)
 ax.xaxis.set_minor_locator(AutoMinorLocator());ax.yaxis.set_minor_locator(AutoMinorLocator());fig.tight_layout(pad=1)
 for ext in ['png','svg']:fig.savefig(O/f'flight_{n}_stable.{ext}',dpi=210)
 plt.close(fig)

summary=pd.DataFrame(rows);summary.to_csv(O/'summary.csv',index=False);pd.concat(allwindows).to_csv(O/'telemetry_selection.csv',index=False)
(O/'selection_protocol.json').write_text(json.dumps({'frozen_model_sha256':modelhash,'model':e['model'],
 'selection':'Non-overlapping 2 s windows, existing relaxed telemetry gates; longest contiguous qualifying run, greater median height breaks duration ties. No field values in selection.',
 'limits':dict(zip(cols,limits.tolist())),'minimum_height_m':2,'minimum_range_valid_fraction':.9,
 'fallback':'If zero passing windows, show the powered candidate minimising the maximum threshold-normalised telemetry ratio, explicitly screen failed.',
 'processing':'Disjoint SET/RESET pairs; same frozen 38 ellipsoid + 47 static residual TL; 40 Hz interpolation, offline sixth-order 8 Hz vector filter, 20 Hz output. No field centring or per-flight refitting.',
 'hardware':'44,45,47 explicitly confirmed unchanged; same configuration assumed for 46 from the same collection, not independently confirmed.',
 'uncertainty':'SD is observed within-window variation, not absolute accuracy or standard error. Calibration and environmental systematics remain.',
 'source_caveat':'Flight 47 is a source flight, although its selected 132–140 s interval does not overlap fitted samples.'},indent=2))
gallery=''.join(f'<figure><img src="flight_{r.flight}_stable.png"><figcaption>{r.status}. '+(r.failed if r.failed else 'Dashed line: mean; pale band: mean ± one within-window SD.')+f' <a href="flight_{r.flight}_stable.svg">SVG</a> · <a href="flight_{r.flight}_selected.csv">Data</a></figcaption></figure>' for r in summary.itertuples())
html='''<!doctype html><html lang="en"><meta charset="utf-8"><meta name="viewport" content="width=device-width, initial-scale=1"><title>Stable field windows: Flights 44–47</title><style>body{font:16px/1.6 Helvetica,Arial,sans-serif;max-width:900px;margin:40px auto;padding:0 20px;color:#222}img{width:100%}figure{margin:35px 0}figcaption{font-size:13px}table{border-collapse:collapse;font-size:14px;display:block;overflow:auto}td,th{padding:7px;border-bottom:1px solid #bbb;text-align:right}a{color:#0072b2}</style><body><h1>Stable field windows: Flights 44–47</h1>
<p>One frozen correction throughout: Flight 38 ellipsoid plus Flight 47 static residual TL. Longest continuous lower-motion interval selected using telemetry only, with higher altitude breaking duration ties. Identical offline 8 Hz vector filtering and 20 Hz output. No per-flight mean alignment.</p>
<p>Flight 46 has no passing interval; its closest candidate is explicitly flagged. Flight 47 is a calibration-source flight, but its displayed interval does not overlap fitted samples. None of these intervals meets every original strict quiet criterion.</p>'''+summary[['flight','start_s','end_s','height_m','mean_nt','sd_nt','status']].to_html(index=False,border=0,float_format=lambda x:f'{x:.2f}')+gallery+'''
<p>SD measures variation in the displayed filtered samples, not absolute field accuracy. Different locations/heights and calibration uncertainty prevent pooling these means into one field value. Hardware unchanged was explicitly confirmed for 44, 45 and 47; the same configuration is assumed for 46.</p>
<p><a href="summary.csv">Summary CSV</a> · <a href="selection_protocol.json">Selection protocol</a> · <a href="telemetry_selection.csv">Every telemetry window</a> · <a href="../results/calibration_package.json">Frozen calibration</a> · <a href="../report.html">Earlier calibration comparison (44, 45, 47)</a></p></body></html>'''
(O/'index.html').write_text(html)
assert modelhash==hashlib.sha256((R/'flight47_frozen_models.json').read_bytes()).hexdigest()
assert not summary.loc[summary.flight==47,'overlaps_calibration_samples'].iloc[0]
print(summary.to_string(index=False));print('PASS: frozen predictions match prior exports; no model refit; all four files exported.')
