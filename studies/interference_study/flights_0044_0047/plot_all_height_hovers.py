"""Identical, frozen field-versus-height analysis across Flights44–47."""
from pathlib import Path
import ast,json,hashlib,zipfile
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.ticker import AutoMinorLocator

ROOT=Path(__file__).resolve().parent;O=ROOT/'height_comparison_all';O.mkdir(exist_ok=True)
# Use the same audited scalar-bin aggregation as the preceding figures.
tree=ast.parse((ROOT/'plot_height_averages.py').read_text())
exec(compile(ast.Module(body=[v for v in tree.body if isinstance(v,ast.FunctionDef) and v.name=='aggregate'],type_ignores=[]),'aggregate','exec'))
package=json.loads((ROOT/'results/calibration_package.json').read_text());c=package['baseline_38'];e=package['selected_residual_47']
frozen_hash=hashlib.sha256((ROOT/'results/flight47_frozen_models.json').read_bytes()).hexdigest()
limits={'gyro_rms_deg_s':20,'roll_sd_deg':2.5,'pitch_sd_deg':2.5,'yaw_sd_deg':3,'current_sd_a':.8,'height_p90_p10_m':.2,'gps_speed_m_s':.35}
plt.rcParams.update({'font.family':'sans-serif','font.sans-serif':['Helvetica','Arial','DejaVu Sans'],'font.size':9,
 'axes.labelsize':10,'axes.titlesize':10,'xtick.direction':'in','ytick.direction':'in','xtick.top':True,'ytick.right':True,'svg.fonttype':'none'})
summaries=[];gallery=[]
for n in [44,45,46,47]:
 d=pd.read_csv(ROOT/f'results/flight_{n}_native.csv')
 v=(d[['bx_ut','by_ut','bz_ut']].to_numpy()-np.array(c['offset_ut']))@np.array(c['matrix']).T
 u=v/np.linalg.norm(v,axis=1)[:,None];x,y,z=u.T
 X=np.column_stack([u,40*(x*x-z*z),40*(y*y-z*z),80*x*y,80*x*z,80*y*z])
 d['native_corrected_total_nt']=1000*np.linalg.norm(v,axis=1)-(X-e['reference_feature_mean'])@np.array(e['coefficients'])
 lo,hi=json.loads((ROOT/f'results/flight_{n}_summary.json').read_text())['airborne_span_s']
 d=d[d.t.between(lo,hi,inclusive='left')].copy()
 q=pd.read_csv(ROOT/f'results/flight_{n}_quiet_selection.csv');rows=[]
 for r in q.itertuples():
  s=d[d.t.between(r.start_s,r.end_s,inclusive='left')]
  required=['height_m','armed','discharge_a','gyro_norm_deg_s','roll_deg','pitch_deg','yaw_deg','latitude','longitude','gps_speed_m_s']
  if len(s)<65 or s[required].isna().any().any():continue
  if not ((s.armed==1).all() and (s.discharge_a>12).all() and r.height_m>=.5 and r.range_valid_fraction>=.9):continue
  failed=[k for k,limit in limits.items() if getattr(r,k)>limit]
  rows.append(dict(start_s=r.start_s,end_s=r.end_s,height_m=r.height_m,
   mean_nt=float(s.native_corrected_total_nt.mean()),sd_nt=float(s.native_corrected_total_nt.std(ddof=1)),
   passes_relaxed=len(failed)==0,passes_original_strict=bool(r.accepted),failed='; '.join(failed),
   threshold_ratio=max(getattr(r,k)/v for k,v in limits.items()),**{k:getattr(r,k) for k in limits}))
 w=pd.DataFrame(rows);assert len(w)>0
 w.to_csv(O/f'flight_{n}_2s_windows.csv',index=False)
 a=aggregate(d,1);a=a[a.complete & a.height_m.ge(.5)].copy()
 turn=float(a.loc[a.height_m.idxmax(),'t'])
 a['branch']=np.where(a.t<=turn,'Before peak height','After peak height')
 a['height_band']=pd.cut(a.height_m,[.5,3,6,9,12,14,17],right=False)
 bands=a.groupby(['height_band','branch'],observed=True).agg(one_second_bins=('mean_nt','size'),median_height_m=('height_m','median'),
   mean_nt=('mean_nt','mean'),between_bin_sd_nt=('mean_nt','std')).reset_index()
 a.to_csv(O/f'flight_{n}_one_second.csv',index=False);bands.to_csv(O/f'flight_{n}_height_bands.csv',index=False)
 if n==45:
  prior=pd.read_csv(ROOT/'flight45_height_hovers/one_second_means.csv')
  np.testing.assert_allclose(a[['t','mean_nt','height_m']],prior[['t','mean_nt','height_m']],atol=1e-7)
  previous=pd.read_csv(ROOT/'flight45_height_hovers/all_2s_windows.csv')
  np.testing.assert_allclose(w[['start_s','height_m','mean_nt']],previous[['start_s','height_m','mean_nt']],atol=1e-7)
 fig,ax=plt.subplots(figsize=(7.3,4.2))
 for branch,color,marker in [('Before peak height','#0072B2','o'),('After peak height','#D55E00','^')]:
  s=a[a.branch==branch];ax.scatter(s.height_m,s.mean_nt,c=color,marker=marker,s=13,alpha=.45,label=f'{branch}: 1 s means')
  b=bands[bands.branch==branch].sort_values('median_height_m')
  ax.plot(b.median_height_m,b.mean_nt,marker+'-',color=color,lw=1.2,ms=4)
 g=w[w.passes_relaxed];near=w[(~w.passes_relaxed)&(w.threshold_ratio<=1.1)]
 if len(g):ax.scatter(g.height_m,g.mean_nt,marker='s',facecolors='none',edgecolors='#222222',s=75,lw=1.1,label='Passes relaxed 2 s hover screen',zorder=4)
 else:ax.text(.02,.97,'No 2 s interval passes the relaxed hover screen',transform=ax.transAxes,ha='left',va='top',fontsize=8,
  bbox=dict(facecolor='white',alpha=.9,edgecolor='none'))
 if len(near):ax.scatter(near.height_m,near.mean_nt,marker='D',facecolors='none',edgecolors='#666666',s=65,lw=1.1,label='Borderline: screen failed',zorder=4)
 ax.set_title(f'Flight {n}: corrected field versus height',loc='left',pad=10)
 ax.set_xlabel('Projected lidar height (m)');ax.set_ylabel('Corrected total field (nT)');ax.set_xlim(0,17)
 ax.ticklabel_format(axis='y',style='plain',useOffset=False);ax.xaxis.set_minor_locator(AutoMinorLocator());ax.yaxis.set_minor_locator(AutoMinorLocator())
 ax.legend(frameon=False,fontsize=7.5,loc='best');fig.tight_layout(pad=1)
 for ext in ['png','svg']:fig.savefig(O/f'flight_{n}_field_vs_height.{ext}',dpi=210)
 plt.close(fig)
 summaries.append(dict(flight=n,one_second_bins=len(a),peak_height_time_s=turn,passing_2s_windows=len(g),borderline_2s_windows=len(near),
  passing_height_min_m=float(g.height_m.min()) if len(g) else None,passing_height_max_m=float(g.height_m.max()) if len(g) else None))
 gallery.append(f'<figure><img src="flight_{n}_field_vs_height.png" alt="Flight {n} field versus height"><figcaption>Flight {n}: {len(g)} intervals pass the relaxed screen; {len(near)} additional intervals are within 10% of every numeric threshold but fail the screen. <a href="flight_{n}_field_vs_height.svg">SVG</a> · <a href="flight_{n}_one_second.csv">1 s data</a> · <a href="flight_{n}_2s_windows.csv">Hover checks</a></figcaption></figure>')

pd.DataFrame(summaries).to_csv(O/'summary.csv',index=False)
(O/'protocol.json').write_text(json.dumps({'flights':[44,45,46,47],'calibration':'Frozen Flight38 ellipsoid + static residual TL47; native paired scalar values.',
 'frozen_models_sha256':frozen_hash,'height_bands_m':[.5,3,6,9,12,14,17],
 'hover_limits':{'window_s':2,'min_native_pairs':65,'min_median_height_m':.5,'min_range_valid_fraction':.9,'armed':True,'min_discharge_a':12,**limits},
 'borderline':'Fails at least one relaxed limit, with every numeric threshold ratio <=1.10; not qualifying.',
 'averaging':'Complete non-overlapping 1s scalar means (>=25 samples, >=0.9s sample span, no gap>0.1s); height requires >=80% valid coverage.',
 'branches':'Before/after global maximum of 1s median height, exactly as previous Flight45 analysis. Not literal ascent/descent: includes plateaus and repeated climbs, especially Flight47.',
 'lines':'Descriptive means in fixed height bands. Sparse or transit observations do not establish quiet-hover fields or a vertical gradient.',
 'notes':['All four figures share 0–17m height axis; vertical axes differ and retain actual nT values.',
 'No field alignment, calibration refit, height correction or magnetic-flatness selection.',
 'Field-height association may include horizontal displacement, time, current, attitude, temperature and calibration errors.',
 '47 is a calibration-source flight. Same hardware assumed for46; user explicitly confirmed44,45,47.']},indent=2))
html='''<!doctype html><html lang="en"><meta charset="utf-8"><meta name="viewport" content="width=device-width,initial-scale=1"><title>Flights44–47: field versus height</title><style>body{font:16px/1.6 Helvetica,Arial,sans-serif;max-width:950px;margin:40px auto;padding:0 20px;color:#222}img{width:100%}figure{margin:35px 0}figcaption{font-size:13px}a{color:#0072b2}</style><body><h1>Flights 44–47: field versus height</h1><p>Same frozen Flight38 ellipsoid + Flight47 static residual TL. Points: 1s scalar averages. Lines: fixed-height-band means. Squares: qualifying relaxed 2s hover intervals. Diamonds: borderline intervals that fail. All horizontal axes span0–17m; vertical scales differ.</p><p>Blue/orange identify before/after the flight's maximum height, not necessarily uninterrupted climb/descent. Flight47 includes repeated climbs. Lower-height observations often come from transit, and sparse bands have weak support. These curves do not establish a pure vertical gradient or absolute field accuracy.</p>'''+''.join(gallery)+'''<p><a href="summary.csv">Summary</a> · <a href="protocol.json">Method</a> · <a href="plots_and_data.zip">Plots and data</a></p></body></html>'''
(O/'index.html').write_text(html)
assert frozen_hash==hashlib.sha256((ROOT/'results/flight47_frozen_models.json').read_bytes()).hexdigest()
with zipfile.ZipFile(O/'plots_and_data.zip','w',zipfile.ZIP_DEFLATED) as z:
 for p in sorted(O.iterdir()):
  if p.is_file() and p.suffix!='.zip':z.write(p,p.name)
with zipfile.ZipFile(O/'plots_and_data.zip') as z:assert z.testzip() is None
print(pd.DataFrame(summaries).round(3).to_string(index=False));print('PASS: Flight45 reproduces prior scalar means and window checks; frozen model unchanged; four PNG/SVG outputs and CSV exports.')
