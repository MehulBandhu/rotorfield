"""Publish tables, figures and limits for the completed revised simulation."""
from pathlib import Path
import json,html,math
import pandas as pd
from reportlab.platypus import SimpleDocTemplate,Paragraph,Spacer,PageBreak,Table,TableStyle
from reportlab.lib.styles import getSampleStyleSheet
from reportlab.lib import colors
from pypdf import PdfWriter,PdfReader
P=Path(__file__).resolve().parent;R=P/'realistic_navigation';(R/'tmp').mkdir(exist_ok=True)
verify=json.loads((R/'results/verification.json').read_text());assert verify['passed']
t=pd.read_csv(R/'results/tracking_summary.csv');a=pd.read_csv(R/'results/regional_summary.csv');pair=pd.read_csv(R/'results/paired_summary.csv');wave=pd.read_csv(R/'results/waveform_calibration.csv');outside=pd.read_csv(R/'results/outside_prior_endpoints.csv')
CASES=['Lite buffer','Toroid 0.5 Hz buffer','Toroid 1 Hz buffer','Toroid 2 Hz buffer'];NAMES=['PPM-Lite','Toroid 0.5 Hz','Toroid 1 Hz','Toroid 2 Hz'];names=dict(zip(CASES,NAMES))
def num(v,d=1):return f'{v:,.{d}f}' if math.isfinite(float(v)) else 'No finite bound'
def pc(v):return f'{100*float(v):.0f}%'
def table_rows(frame):
 return [[names[r.case],num(r.median_m),num(r.p95_m),pc(r.fraction_within200),pc(r.coverage95),pc(r.mean_p200)] for r in frame.itertuples()]
head=['Sensor','Median (m)','P95 (m)','Within 200 m','95% coverage','Mean P200']
styles=getSampleStyleSheet();styles['BodyText'].fontSize=9.5;styles['BodyText'].leading=13;styles['BodyText'].spaceAfter=9;styles['Title'].fontSize=23;styles['Title'].leading=27;styles['Title'].textColor=colors.HexColor('#173447');styles['Heading2'].keepWithNext=True
story=[];htmlparts=[]
def title(s):story.append(Paragraph(s,styles['Title']));htmlparts.append('<h1>'+html.escape(s)+'</h1>')
def heading(s):story.append(Paragraph(s,styles['Heading2']));htmlparts.append('<h2>'+html.escape(s)+'</h2>')
def para(s):story.append(Paragraph(html.escape(s),styles['BodyText']));htmlparts.append('<p>'+html.escape(s)+'</p>')
def tab(headers,rows):
 data=[[Paragraph(html.escape(str(v)),styles['BodyText']) for v in row] for row in [headers]+rows];table=Table(data,repeatRows=1,hAlign='LEFT',colWidths=[90]+[(511-90)/(len(headers)-1)]*(len(headers)-1));table.setStyle(TableStyle([('BACKGROUND',(0,0),(-1,0),colors.HexColor('#e7eff3')),('GRID',(0,0),(-1,-1),.25,colors.HexColor('#c9d5dc')),('VALIGN',(0,0),(-1,-1),'TOP'),('TOPPADDING',(0,0),(-1,-1),5),('BOTTOMPADDING',(0,0),(-1,-1),2)]));story.extend([table,Spacer(1,10)]);htmlparts.append(pd.DataFrame(rows,columns=headers).to_html(index=False,escape=True))
def page():story.append(PageBreak())
title('Continuous magnetic navigation');para('Simulation revision | 27 November 2026 | Same GSI survey; original study preserved')
heading('What changed')
para('The regional method now maintains joint hypotheses for current position, heading correction and speed scale. Aided velocity is corrected at every propagation step; magnetic observations update these evolving hypotheses. Unknown magnetic offset and spatially correlated field error are marginalized. This replaces the earlier fixed translation of a dead-reckoned path. The revision also uses a two-state offset/spatial-error model and a fixed 2% broad-outlier likelihood. Before/after results compare the whole revised pipeline; they do not isolate the heading correction alone.')
para('The estimator receives maps, an external starting prior, aided displacement and available readings. Truth is confined to the simulator and scorer. Fractional availability times extrapolate from past aiding samples; no future aiding sample or future magnetic reading is used. Magnetic prediction accounts for the recording window and the delay to availability.')
para('The main frozen evaluation contains 4,800 known-start tracking runs and 400 regional runs over 100 new routes and four path families. Twenty additional development routes are reserved and were not used to fit the filter. Evaluation centers are at least 8 km from development centers; route footprints can overlap. All four buffered sensor cases are retained. Parameters were fixed before the final causal evaluation; no evaluation route was replaced based on performance.')
heading('Original example: no best-run selection')
rows=[]
for n in [32768,65536,131072]:
 p0=pair[pair.particles.eq(n)].set_index('case');rows.append([f'{n:,}',num(p0.loc[CASES[0],'error_m']),num(p0.loc[CASES[2],'error_m'])])
tab(['Particles','Lite error (m)','Toroid 1 Hz error (m)'],[['Old fixed path','296.9','296.9']]+rows)
para('The continuous filter changes the result, but the regional solution is materially sensitive to particle count. These are numerical sensitivity results, not established instrument accuracy. The animation uses the preselected 65,536-particle case, not whichever count performs best.')
page();title('Held-out navigation results')
para('Every row below contains 100 evaluation routes. Errors are current-position errors at the common 10 km deadline. P95 is an empirical nearest-rank percentile, including failed estimates in the denominator. P200 is posterior mass within 200 m of the posterior mean; it is not independently calibrated flight-success probability. Mean P200 averages reported posteriors; missing solutions remain failures in the error and coverage denominators.')
heading('Known start: independent field truth, 60 m/s')
g=t[t.speed.eq(60)&t.scenario.eq('independent')].set_index('case').loc[CASES].reset_index();tab(head,table_rows(g));para(f'The paired dead-reckoning-only median is {num(g.dr_median_m.iloc[0])} m. Starting uncertainty is 50 m per axis. The motion scenario uses uncertain heading and speed-aided displacement, not a hardware-calibrated raw-IMU INS.')
heading('Known start: mismatch and dropouts, 60 m/s')
g=t[t.speed.eq(60)&t.scenario.eq('mismatch')].set_index('case').loc[CASES].reset_index();tab(head,table_rows(g));para('Mismatch doubles unresolved field strength, changes its gradient scaling, adds heavy-tailed outliers and uncorrected temporal variation, includes rotation error and removes 30% of readings. The filter keeps its nominal error model. These are deliberately specified stresses, not measured PPM failure probabilities.')
heading('Regional search: 20 by 20 km prior, 25 m/s')
g=a.set_index('case').loc[CASES].reset_index();tab(head,table_rows(g));para('Coverage is the fraction of truths inside the model-reported radial 95% region. Values below 95% expose overconfidence. More readings or a narrower posterior do not establish a valid fix. Finite particle support and uncalibrated uncertainty prevent an operational regional-navigation claim.')
page();title('Signal model, controls and limits')
heading('Precession signal and frequency estimation')
para('The reference model integrates the changing magnetic field into precession phase, applies a decaying signal envelope and clock error, and estimates frequency using an FFT-initialized single-tone likelihood fit. Synthetic signal noise is calibrated to the supplied model-floor upper bound; independent per-cycle frequency jitter fills the buffered reading-noise budget. This decomposition and relaxation times are explicit model scenarios. Mount-dependent dead zones, full vector spin dynamics and the actual analog/firmware chain remain unvalidated. They are not a measured sensor transfer function or the confirmed deployed Pico estimator. A separate archived-STM32 estimator comparison executes its original DSP math with acquisition I/O stubbed on the host.')
tab(['Sensor','Buffered target (nT)','Independent validation RMS (nT)'],[[names[r.case],num(r.target_nt,2),num(r.validation_rms_nt,2)] for r in wave.itertuples()])
para('The signal sweep contains 50,176 synthesized waveforms: four sensor cases, seven along-track gradients, seven speeds and 256 noise realizations. Noise-free stationary recovery and independent stationary-noise checks pass. The plotted gradient cases are conditional sensitivities, not a claim that every route has those gradients; actual route gradient statistics are exported. The Lite clock reference assumes PPS lock; denied-area holdover requires measurement. Thirty-two additional navigation runs use actual reference frequency estimates, comparing uniform-window prediction with phase-weighted timing on four preselected routes. No P95 or sensor ranking is inferred from that small cohort.')
heading('Additional controls')
para('Thirty-two particle-count checks cover four preselected evaluation routes. Eight outside-initial-prior controls test unsupported starts; '+str(int(outside.ever_wrong_fix.sum()))+' of these ever produced a confidently wrong trigger. The trigger requires 99% mass within 200 m and persistence for 20 seconds; it is a model-confidence diagnostic, not a validated operational acceptance rule. These counts are too small to establish a rare-failure rate.')
para('Thirty-two altitude runs test 10 m and 20 m above the survey plane with Fourier upward continuation. The known-height control assumes exact height. An analytic sinusoidal attenuation test passes. This is a planar sensitivity test, not a terrain-following model or validation of barometer error. No downward continuation is used.')
heading('Existing sensor evidence')
logs=pd.read_csv(R/'results/existing_ppm_log_audit.csv')
tab(['Ground log','Energised / OK','Median logged error (nT)','Median positive decay (ms)'],[[r.file,f'{r.energised_rows} / {r.energised_ok}',num(r.median_logged_error_nt,3),num(r.median_positive_decay_ms,0)] for r in logs.itertuples()])
para('Logged error is the firmware fit estimate, not independent accuracy. Whole-log scatter mixes movement and site changes. Zero decay values are censored/unresolved diagnostics. Archived STM32 code uses an amplitude-weighted zero-crossing fit; its identity with the current Pico build is unconfirmed. The additional 2,304-signal host benchmark keeps its coarse scan, biquad and crossing fit, while replacing hardware acquisition and relay operations only. Its independent clean-noise calibration does not reproduce the target budget at 1 and 2 Hz; those results are estimator-model sensitivities, not matched-noise sensor comparisons or hardware predictions.')
page();title('Verification and remaining validation');heading('What the checks establish')
para('Run completeness, source hashes, past-only timing, propagation, uncertainty quantiles and measured-log adapter checks pass. Original study sources and the native survey remain unchanged. Passing software verification does not mean that navigation accuracy, numerical convergence or probability calibration passes. Figures and CSVs retain the failures.')
heading('What still needs measurement')
para('The deployed Pico firmware source and synchronized in-flight ADC/IMU/GNSS logs remain unavailable. Existing November PPM ground-survey logs and an older STM32 firmware package were found locally and audited. Some rows contain GPS fixes, all outside this GSI raster. These ground logs are useful sensor evidence, not a validation flight over the navigation map. A strict measured-log replay adapter is included; truth enters only after navigation. Input magnetic values must use the same background-field reference as the survey anomaly map; raw total-intensity PPM logs require preprocessing. Hardware-in-loop and shadow-mode flight validation remain outstanding. Platform magnetic interference remains excluded as requested. This study does not establish flight reliability.')
para('Reference conversion: NIST CODATA 2022 shielded proton gyromagnetic ratio in water, https://physics.nist.gov/cgi-bin/cuu/Value?gammappbar. Reference methods: Canciani and Raquet, Airborne Magnetic Anomaly Navigation (2017), https://scholar.afit.edu/facpub/3856/; Blakely et al., Comparative Analysis of Different Magnetic Anomaly Datasets Using Navigation Performance with Flight Test Data (2025), https://scholar.afit.edu/facpub/2914/.')
def footer(canvas,doc):canvas.setFont('Helvetica',8);canvas.setFillColor(colors.HexColor('#52616b'));canvas.drawString(42,24,'Simulation revision | Measurements required for hardware validation');canvas.drawRightString(553,24,str(doc.page))
front=R/'tmp/front.pdf';SimpleDocTemplate(str(front),leftMargin=42,rightMargin=42,topMargin=34,bottomMargin=42).build(story,onFirstPage=footer,onLaterPages=footer)
w=PdfWriter();w.append(str(front));figs=sorted((R/'figures').glob('[0-9][0-9]_*.pdf'))
for p in figs:w.append(str(p))
w.add_metadata({'/Title':'Continuous Magnetic Navigation - Simulation Revision'});w.write(str(R/'CONTINUOUS_NAVIGATION.pdf'))
# Full speed tables follow the concise report in the offline HTML.
full=t.copy();full['case']=full.case.map(names);full=full[['scenario','case','speed','n','median_m','p95_m','fraction_within200','coverage95','mean_p200']].round(3)
gallery=''.join(f'<section><h2>{p.stem.replace("_"," ")}</h2><a href="figures/{p.name}"><img loading="lazy" src="figures/{p.stem}.png" alt="{p.stem}"></a></section>' for p in figs)
body=''.join(htmlparts)
pagehtml='''<!doctype html><html lang="en"><meta charset="utf-8"><meta name="viewport" content="width=device-width,initial-scale=1"><title>Continuous magnetic navigation</title><style>body{font:16px/1.6 system-ui;color:#173447;background:#f4f7f9;margin:0}main{max-width:1150px;margin:auto;padding:28px}p{max-width:95ch}table{border-collapse:collapse;background:white;width:100%;font-size:14px;margin:20px 0}td,th{padding:9px;border:1px solid #ccd7de;text-align:left}th{background:#e7eff3}section{background:white;margin:24px 0;padding:20px}img,video{max-width:100%;height:auto}a{color:#006d8d}.scroll{overflow-x:auto}</style><main><p><a href="CONTINUOUS_NAVIGATION.pdf">PDF report</a> | <a href="results/verification.json">Verification</a> | <a href="METHOD.md">Method</a></p><video controls preload="metadata" poster="presentation/preview_672.png" src="presentation/continuous_navigation.mp4"></video>'''+body+'<h2>All speeds</h2><div class="scroll">'+full.to_html(index=False)+'</div>'+gallery+'</main></html>'
(R/'REPORT.html').write_text(pagehtml);print('Report PDF pages:',len(PdfReader(R/'CONTINUOUS_NAVIGATION.pdf').pages))
