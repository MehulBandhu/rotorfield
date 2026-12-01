"""Publish same-window method agreement and calibration sensitivity without pooling field truth."""
from pathlib import Path
from zipfile import ZipFile,ZIP_DEFLATED
import json
import pandas as pd
ROOT=Path(__file__).resolve().parent;P=ROOT/'quiet_comparison'
r=pd.read_csv(P/'all_window_methods.csv');w=pd.read_csv(P/'windows.csv');s=json.loads((P/'summary.json').read_text())
core=['F37_96','F41_172','F42_124','F42_92','F43_72']
methods=['ellipsoid38','rawtl37_anchored','residual42','pooled4142']
labels={'ellipsoid38':'Ellipsoid38','rawtl37_anchored':'FullTL37†','residual42':'Ellipsoid38 + TL42','pooled4142':'Ellipsoid38 + TL/current41+42'}
rows=[]
for win in core:
 z=w[w.window_id==win].iloc[0]
 row={'Flight / interval / height':f'{z.flight}: {z.start_s:.0f}–{z.end_s:.0f}s / {z.height_m:.2f}m',
      'Motion qualification':'Strict' if z.strict else 'Relaxed'}
 for method in methods:
  x=r[(r.window_id==win)&(r.method==method)].iloc[0]
  row[labels[method]]=f'{x.mean_nt:.0f} ± {x.sd_nt:.0f}'+(' *' if x.source_flight_used else '')
 rows.append(row)
table=pd.DataFrame(rows);table.to_csv(P/'main_table.csv',index=False)
high=r[(r.window_id=='F43_72')&r.method.isin(methods)][['method','mean_nt','sd_nt','conditional_low_nt','conditional_high_nt']].copy()
high.method=high.method.map(labels);high=high.round(0)
near=pd.read_csv(P/'nearby_cross_flight_differences.csv')
small=near[near.method.isin(methods)].copy();small.method=small.method.map(labels)
raw=pd.read_csv(P/'raw_tl37_dc_gauge.csv');raw=raw[raw.window_id.isin(core)]
limits=''.join(f'<li>{x}</li>' for x in s['limitations'])
figures=''.join(f'<figure><a href="flight_{n}_method_agreement.svg"><img src="flight_{n}_method_agreement.png"></a><figcaption>Flight{n}: same preselected observations for every method. Points:mean; bars:±1 sample standard deviation. Source-flight use is flagged in the data.</figcaption></figure>' for n in [37,41,42,43])
(P/'index.html').write_text(f'''<!doctype html><html lang="en"><meta charset="utf-8"><meta name="viewport" content="width=device-width,initial-scale=1"><title>High-window field agreement across calibrations</title>
<style>body{{font:14px/1.5 Helvetica,Arial;max-width:1200px;margin:25px auto;padding:20px;color:#182c39}}table{{border-collapse:collapse;font-size:13px}}td,th{{padding:9px;text-align:left;border-bottom:1px solid #ddd}}img{{max-width:100%;height:auto}}figure{{margin:30px 0}}figcaption,details{{font-size:13px}}a{{color:#0072b2}}.table{{overflow-x:auto}}</style>
<body><h1>High-flight readings: do calibration methods agree?</h1>
<p>At Flight43's highest selected window, nominal means differ by104nT across the four displayed methods while sampleSD is13–35nT. Joint calibration sensitivity spans roughly1.2–1.5µT. Small scatter and method agreement do not establish absolute accuracy.</p>
<p><a href="quiet_comparison.zip">Download figures,data andmethods</a> · <a href="all_window_methods.csv">All8methods ×15windows</a> · <a href="summary.json">Sensitivity assumptions andprovenance</a></p>
<h2>Highest andstrict-quiet examples</h2><p>Mean±sampleSD, in nT. Same40Hz interpolation,8Hz low-pass and20Hz evaluation pipeline for every method; these SDs are not the earlier unfiltered native SDs. The15windows come from prior height/motion criteria, not from low corrected scatter.</p>
<div class="table">{table.to_html(index=False)}</div>
<p>*The recording was a powered training source for that method, so this is not independent cross-flight validation. Some displayed windows themselves lie outside the fitted time intervals; source-flight overlap is still conservatively flagged.</p>
<p>†The raw full-TL37 model's originalDC is undetermined. For display we subtract1828.4nT, calculated only from Flight37's calibration samples, so its source-training mean matches the existing ellipsoid baseline. No test-flight mean was used. This borrows a reference; it does not independently establish absolute field.</p>
<p>TL37 residual-only,TL41,andother pooled variants are also retained in the fullCSV. The residual-only TL37 fit is strongly regularized anddid not meet the earlier improvement screen; agreement with its baseline is not an independent confirmation.</p>
{figures}
<h2>Short-term scatter versus parameter sensitivity</h2><figure><a href="flight43_scatter_vs_calibration_sensitivity.svg"><img src="flight43_scatter_vs_calibration_sensitivity.png"></a><figcaption>Flight43,72–74s. Thick segment:mean±sampleSD. Thin segment:conditional joint calibration-resampling sensitivity; not total accuracy bounds.</figcaption></figure>
{high.to_html(index=False)}
<p>For300draws, a block-bootstrap static calibration from Flight38 is combined with independent6s/12s block resampling of each relevant powered training source. Residual coefficients are refitted with the original model andridge fixed. Shared sources use identical draws across methods. Test flights are never fitted or recentered. Reported ranges envelope the2.5–97.5percentiles for the two block lengths. Gain uncertainty, spatial gradients andother systematic model errors remain excluded.</p>
<h2>Nearby cross-flight comparisons</h2>
<p>Four geometry-screened pairs are available among these windows:≤1m horizontal separation and≤0.25mheight difference. GPS uncertainty andthe unmeasured sensor lever arm prevent confirmed same-point repeats. Values below are field difference(windowB−windowA), not reference errors. Comparisons involving training-source flights are explicitly flagged.</p>
{small.round(2).to_html(index=False)}
<p>For example, Flight37 at88–90s andFlight41 at172–174s are about1m apart in reported GPS, with0.05mheight difference. Ellipsoid38 gives−138nT; the residual model trained on42 gives−53nT. Both recordings are excluded from the latter fit, but true spatial/temporal field differences remain unknown.</p>
<h2>Raw full-TL DC bookkeeping</h2>{raw[['window_id','unanchored_raw_TL37_mean_nt','training_only_anchored_mean_nt','source_anchor_nt','sd_nt']].round(1).to_html(index=False)}
<h2>Interpretation</h2><p>Retain the static calibration as a working baseline. The41+42 residual candidate shows incremental transfer evidence,but it is not an absolute-field calibration. Confidence needs new source-held-out recordings covering the intended orientations andloads,andindependent reference measurements at controlled positions/heights. Never average these correlated methods into a supposedly high-confidence consensus.</p>
<details><summary>Limits</summary><ul>{limits}</ul></details></body></html>''')
with ZipFile(P/'quiet_comparison.zip','w',ZIP_DEFLATED) as z:
 for f in sorted(P.iterdir()):
  if f.is_file() and f.suffix!='.zip':z.write(f,f.name)
 for name in ['compare_quiet_fields.py','publish_quiet_comparison.py','verify_quiet_comparison.py']:z.write(ROOT/name,name)
print(table.to_string(index=False));print(P/'index.html')
