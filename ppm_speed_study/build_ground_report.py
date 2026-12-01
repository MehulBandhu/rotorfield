"""Ground-velocity and 5/25/50 km waypoint comparison, with unsupported cases exposed."""
from pathlib import Path
import json,html,math
import pandas as pd,numpy as np
from reportlab.platypus import SimpleDocTemplate,Paragraph,Table,TableStyle,Spacer,PageBreak
from reportlab.lib.styles import getSampleStyleSheet
from reportlab.lib import colors
from pypdf import PdfReader,PdfWriter
P=Path(__file__).resolve().parent;R=P/'ground_velocity_study';assert json.loads((R/'verification.json').read_text())['all_4000_rows_checked'];s=pd.read_csv(R/'results/summary.csv');cs=pd.read_csv(R/'results/launch_calibration_summary.csv');allm=pd.concat([s,cs],ignore_index=True);heads=['Lite buffer','Toroid 1 Hz buffer'];names={'air':'Airspeed + wind estimate','ground_body':'Body ground velocity: factory prior','ground_body_launchcal':'Body ground velocity: launch calibrated','ground_course_1pct':'Optimistic 1% speed + course'};aids=list(names);hn={'Lite buffer':'PPM-Lite','Toroid 1 Hz buffer':'Toroid 1 Hz'};styles=getSampleStyleSheet();styles['BodyText'].fontSize=9;styles['BodyText'].leading=13;styles['BodyText'].spaceAfter=8;story=[];parts=[]
def fmt(x):return f'{x:,.0f}' if math.isfinite(float(x)) else 'Unbounded'
def pct(x):return f'{100*x:.0f}%'
def title(t):story.append(Paragraph(t,styles['Title']));parts.append('<h1>'+html.escape(t)+'</h1>')
def head(t):story.append(Paragraph(t,styles['Heading2']));parts.append('<h2>'+html.escape(t)+'</h2>')
def para(t):story.append(Paragraph(html.escape(t),styles['BodyText']));parts.append('<p>'+html.escape(t)+'</p>')
def page():story.append(PageBreak())
def table(h,rows,widths=None):
 data=[[Paragraph(html.escape(str(x)),styles['BodyText']) for x in row] for row in [h]+rows];t=Table(data,colWidths=widths or [511/len(h)]*len(h),repeatRows=1);t.setStyle(TableStyle([('BACKGROUND',(0,0),(-1,0),colors.HexColor('#e4eef2')),('GRID',(0,0),(-1,-1),.25,colors.HexColor('#c3d3dc')),('VALIGN',(0,0),(-1,-1),'TOP'),('TOPPADDING',(0,0),(-1,-1),4),('BOTTOMPADDING',(0,0),(-1,-1),3)]));story.extend([t,Spacer(1,9)]);parts.append(pd.DataFrame(rows,columns=h).to_html(index=False))
def rows(cohort,L):
 out=[]
 for aid in aids:
  g=allm[allm.cohort.eq(cohort)&allm.length_km.eq(L)&allm.aiding.eq(aid)].set_index('case');out.append([names[aid],fmt(g.loc[heads[0],'median_m']),fmt(g.loc[heads[0],'p95_m']),pct(g.loc[heads[0],'within100']),fmt(g.loc[heads[1],'median_m']),fmt(g.loc[heads[1],'p95_m']),pct(g.loc[heads[1],'within100'])])
 return out
headers=['Aiding','Lite median (m)','Lite all-P95 (m)','Lite B≤100 m','Toroid median (m)','Toroid all-P95 (m)','Toroid B≤100 m'];widths=[145]+[61]*6
title('Measured ground velocity and longer flights');para('Paired waypoint simulation | 28 November 2026 | 5,400 mission runs + 320 numerical checks')
head('What was tested')
para('The hypothesis was that replacing airspeed-plus-estimated-wind with measured ground velocity would reduce actual waypoint miss to roughly 20–30 m, and that longer flights would allow calibration errors to settle. Results are reported without adjusting the model to meet that target. The primary metric remains true aircraft distance from B at the first onboard arrival declaration, when the estimate enters a 20 m circle.')
para('Interpretation limit: the 5 km numerical checks are comparatively stable, but the 50 km body-ground cases show material particle-count sensitivity. The long-leg tables are exploratory output from the fixed 4,096-particle implementation, not established physical accuracy or a hardware ranking. The higher-count audit is reported in full.')
head('The same original 100 missions, 5 km')
table(headers,rows('original',5),widths)
para('All 200 original airspeed endpoint scores reproduce the previous study to 1e-8 m, including missing arrivals. The new aiding models fly from those same starts with the same commanded B, field and weather draws. Their flown paths can differ because each navigator steers its own aircraft.')
para('At arrival, the absolute difference between actual B miss and instantaneous position-estimation error is at most 20 m, by the triangle inequality. Closed-loop steering changes the path and measurements, but it is not a separate unbounded error added to an otherwise accurate position estimate. In-flight median accuracy and accuracy at the arrival instant can still differ substantially.')
para('A median of 30 m would mean half the simulated missions finish closer than about 30 m, not that every mission is accurate to 30 m. All-P95 includes missing arrivals as unbounded. B≤100 m includes every mission; unsupported conditions are conservatively unsuccessful in this fraction, not asserted real-world crashes.')
page();title('Longer legs: destination score')
for L in [5,25,50]:
 head(f'{L} km A-to-B leg, 25 m/s airspeed');table(headers,rows('long',L),widths)
para('These rows use a second paired cohort with the same 100 geographic starting sites, new error seeds, and map-supported 50 km directions. The direction stays fixed across 5/25/50 km at each site. Twenty-two headings change from the original cohort solely to remain within survey coverage. Do not read a difference between the two 5 km cohorts as a length effect.')
page();title('Failures, unsupported conditions and tails')
para('The magnetic-height model covers 0–40 m above the survey plane. Leaving that range means this simulation cannot evaluate the remaining navigation. It is not an aircraft crash. Longer flights have more opportunity to leave the range. For a finite-distance success score, the reported fraction is a conservative demonstrated rate: unsupported cases have unknown outcomes. An unbounded all-P95 means there are too many unscored arrivals to bound the 95th percentile, not an infinite physical distance.')
rows2=[]
for L in [5,25,50]:
 for aid in aids:
  g=allm[allm.cohort.eq('long')&allm.length_km.eq(L)&allm.aiding.eq(aid)].set_index('case');x=g.loc[heads[0]];y=g.loc[heads[1]];rows2.append([f'{L} km / '+names[aid],f'{int(x.arrivals)} / {int(y.arrivals)}',f'{int(x.height_unsupported)} / {int(y.height_unsupported)}',f'{int(x.left_map)} / {int(y.left_map)}',f'{int(x.timeout)} / {int(y.timeout)}',fmt(x.arrivals_only_p95_m)+' / '+fmt(y.arrivals_only_p95_m)])
table(['Leg / aiding','Arrivals Lite / Tor','Unsupported height L / T','Left map L / T','Timeout L / T','Arrival-only P95 L / T (m)'],rows2,[172,62,65,60,60,92])
para('Arrival-only P95 describes the subset with a declared arrival. It is a conditional diagnostic and cannot replace all-mission reliability. Actual map exits, timeouts and particle-support failures are separate from unsupported height in the raw summaries.')
page();title('Motion aiding and controls')
para('The 1% comparison is not the same as adding an arbitrary ground-speed sensor. Its constant direction sigma is about 0.36 degrees, versus a 2-degree initial compass uncertainty in the body sensor case. Both comparisons retain the same magnetic map, map residuals, sensor cycles and no-base-station temporal variation.')
table(['Aiding model','Measurement / uncertainty','What navigation receives'],[
 ['Airspeed + wind estimate','2% speed scale; 2-degree initial heading; 10 deg/hour gyro drift','Noisy airspeed and heading; wind is estimated from a noisy last-GNSS launch observation and magnetic updates.'],
 ['Body ground velocity','Forward/right components; 2% scale; 0.3 m/s noise per axis; same compass and gyro','Measured ground displacement rotated with measured attitude. No wind enters position propagation. Guidance uses corrected measured ground course.'],
 ['Launch-calibrated body ground','Same physical sensor and weather; one observed GNSS velocity before loss, 0.2 m/s per-axis uncertainty','A posterior over heading and scale, never the true biases. No later GNSS. This uses data the airspeed launch-wind calculation already has.'],
 ['Optimistic 1% speed + course','DRModel(0.01): sigma0 0.0063246; GM sigma half that, tau 1,800 s; 0.05 m/s speed noise; 0.2-degree course noise','Ground speed and course, with substantially better direction and scale budgets than the body sensor. This is a legacy aiding model, not measured hardware.']],[115,184,212])
para('The earlier body-ground presentation used a 2-degree constant compass bias plus 1-degree bounded wander with a 300 s correlation time. This study deliberately retains the current initial heading plus 10 deg/hour gyro-drift model to isolate the velocity replacement. At 2,000 s the drift contribution alone has about 5.6-degree sigma before estimation. The two heading models are not equivalent, and the earlier 15–20 m result cannot be assigned to a generic ground-speed sensor specification.')
para('The ground sensor is assumed available at 10 Hz with noise correlation 0.5 s. This approximately preserves the long-time integrated noise variance of the older 1 Hz white-noise budget, but changes its update timing. Actual altitude/range limits, texture dependence, mounting, latency and availability remain unvalidated. A scalar speed alone cannot remove crosswind; two horizontal velocity components are required for the body model used here.')
head('Dead reckoning without magnetic correction')
dr=s[s.cohort.eq('long')&s['case'].eq('dr')];table(['Leg','Airspeed median B miss','Body ground median B miss','1% speed/course median B miss'],[[f'{L} km']+[fmt(dr[dr.length_km.eq(L)&dr.aiding.eq(aid)].median_m.iloc[0]) for aid in ['air','ground_body','ground_course_1pct']] for L in [5,25,50]],[70,147,147,147])
head('Reading availability at 50 km')
ra=[]
for aid in aids:
 g=allm[allm.cohort.eq('long')&allm.length_km.eq(50)&allm.aiding.eq(aid)].set_index('case');x=g.loc[heads[0]];y=g.loc[heads[1]];ra.append([names[aid],fmt(x.median_readings)+' / '+fmt(y.median_readings),pct(x.median_acceptance)+' / '+pct(y.median_acceptance),str(int(y.sensor_endurance_exceeded))])
table(['Aiding','Median valid readings Lite / Tor','Median acceptance Lite / Tor','Toroid elapsed >55 min /100'],ra,[172,110,119,110])
para('Fixed manual tuning windows and signal-quality gates remain active. Toroid readings stop after 55 minutes; the aircraft then continues with aiding alone. Lite power duration is assumed sufficient because no endurance figure was supplied.')
page();title('Learning, numerical accuracy and limits')
para('The dense curves use the first actual along-track kilometre crossings from 1 to 49 km during the 50 km missions. The terminal 50 km bin is excluded because most successful aircraft declare arrival just before crossing it; keeping only overshooting aircraft would create an artificial endpoint spike. They show position error during flight, rather than distance to B at arrival. Their bands are 10th–90th percentiles among missions reaching that crossing. The accompanying count curves expose censoring; these are not fifty new independent endpoint trials per mission.')
para('Endpoint bands use 2,000 geographic block-bootstrap resamples of the same 34 geographic blocks. They describe uncertainty in the population statistic, not an operational 95% protection radius. Numerical checks use eight additional error-seed missions at the existing sites and compare 4,096 with 16,384 particles at 5 and 50 km. Both counts are retained without choosing the more favorable answer. Changing particle count can also change steering and the subsequent true path; this is an operational numerical check, not integration on a fixed observation sequence.')
num=pd.read_csv(R/'results/numerical_summary.csv');nn=[]
for r in num.itertuples():nn.append([f'{int(r.length_km)} km / '+hn[r.case]+' / '+names[r.aiding],fmt(r.median_4096_m),fmt(r.median_16384_m),fmt(r.median_abs_change_m)])
table(['Numerical check','Median B miss, 4,096','Median B miss, 16,384','Median absolute per-mission change'],nn,[235,92,92,92])
page();title('Higher-count audit: limits on the long-flight conclusion')
para('The initial 4,096/16,384-particle audit showed material movement in 50 km body-ground outcomes. The same eight check missions were therefore extended to 32,768 and 65,536 particles, for both body-ground configurations and both magnetic heads. No favorable count is chosen to support a hardware claim. Main mission tables retain their frozen 4,096-particle configuration and must be read as exploratory where this sensitivity is material.')
hc=pd.read_csv(R/'results/high_count_summary.csv');hh=[]
for aid in ['ground_body','ground_body_launchcal']:
 for case in heads:
  z=hc[hc.aiding.eq(aid)&hc['case'].eq(case)].set_index('particles');hh.append([hn[case]+' / '+names[aid]]+[fmt(z.loc[n,'median_m']) for n in [4096,16384,32768,65536]])
table(['50 km check, eight missions','Median B miss: 4,096','16,384','32,768','65,536'],hh,[223,72,72,72,72])
changes=pd.read_csv(R/'results/high_count_changes.csv');table(['Final count comparison','Median absolute per-mission B-miss change (m)','Maximum change (m)'],[[hn[r.case]+' / '+names[r.aiding],fmt(r.median_abs_change_m),fmt(r.max_abs_change_m)] for r in changes[changes.to_particles.eq(65536)].itertuples()],[247,142,122])
para('A numerically sensitive particle approximation cannot establish that the physical sensor fails to reach a particular accuracy. Conversely, a favorable large-count result on eight missions cannot establish a reliable 100-mission field accuracy. The defensible result is the stable short-leg comparison plus an explicit unresolved estimator-convergence limit for long body-ground flights; field validation remains outstanding.')
page();title('50 km with turns: the Z-route control')
para('The earlier presentation used a Z route with 15/20/15 km legs, two 90-degree turns and 300 m rounded corners. A straight 50 km leg is therefore not a reproduction of that geometry. This extra control uses the same 100 geographic starts, spatial fields and weather seeds as the straight long cohort. Map coverage alone selects the Z turn sign and, where necessary, heading.')
zsum=pd.read_csv(R/'results/z_control_summary.csv');rr=[]
for aid in ['ground_body','ground_body_launchcal']:
 for case in heads:
  st=allm[allm.cohort.eq('long')&allm.length_km.eq(50)&allm.aiding.eq(aid)&allm['case'].eq(case)].iloc[0];zt=zsum[zsum.aiding.eq(aid)&zsum['case'].eq(case)].iloc[0];rr.append([hn[case]+' / '+names[aid],fmt(st.median_m),fmt(zt.median_m),fmt(zt.p95_m),pct(zt.within100),str(int(zt.height_unsupported))])
table(['Ground-aided navigator','Straight median (m)','Z median (m)','Z all-P95 (m)','Z B≤100 m','Z height unsupported'],rr,[181,66,66,66,66,66])
para('Both routes have nominal 50 km path length, but the Z endpoint is only about 36 km from the start. They encounter different magnetic features; this is a route-geometry control, not proof that turns alone cause any change. The 600 added runs include factory-prior and launch-conditioned body-ground navigation for both heads, plus ground DR and truth-guided controls. No 1% bridge or airspeed Z results are inferred from these cases.')
page();title('What this comparison can establish')
para('A roughly constant error in metres after successful map lock is a plausible operating regime, not a guarantee for arbitrary distances, maps or aiding. Longer flights give the estimator more data but also more exposure to temporal field changes, drift, weak gradients, mode ambiguity, numerical loss and unsupported conditions. Endpoint tails and availability must be checked alongside in-flight medians.')
para('Removing map residual error alone does not isolate a motion-sensor error budget. The remaining error includes retained sensor terms, map/offset ambiguity, the 20 m arrival rule, the navigator model and particle approximation. The earlier navloop DECISIONS N3 itself recorded about 70 m with the P sensor errors zero and identified a limitation of that first filter extension. A single remaining-error number therefore does not prove that the motion sensors are the sole limit.')
para('The earlier 12 m study used a different motion-aiding and field/filter setup and scored in-flight estimation error. This study changes only the specified aiding within the current closed-loop simulation, then tests longer legs. Agreement or disagreement is a computational cross-check, not an independently validated hardware accuracy claim.')
para('Each physical path generates its own readings online; there are no truth pose or true wind resets. Spatial field error is fixed per mission and reused on any revisits. The first 2,400 s of the old noise streams are preserved exactly; latent processes continue conditionally to a common 5,120 s horizon. The map and aircraft assumptions remain the previous planar-height and coordinated-turn scenario, not terrain following or full 6-DOF validation.')
para('Toroid new magnetic readings stop at the planned 55-minute buffered endurance. Aiding continues after that. Lite endurance was not supplied, so adequate power is assumed. Aircraft endurance, actual sensor capability at this altitude/speed, synchronized firmware/IMU recordings, and platform magnetic interference remain unvalidated or excluded. These results do not establish a purchase recommendation for a ground-speed sensor.')
para('Source budgets: present/sensor_model.md, flights/src/fl/aircraft.py DRModel and navloop/DECISIONS.md in the existing orca-magnav-drive project. The archived budget documents are included in the output package for provenance; their numerical values are assumptions reused here, not specifications verified for a selected device.')

def footer(c,d):c.setFont('Helvetica',8);c.drawString(42,24,'Conditional simulation | B arrival score | GNSS at start only | Platform magnetic field excluded');c.drawRightString(553,24,str(d.page))
front=R/'tmp/front.pdf';SimpleDocTemplate(str(front),leftMargin=42,rightMargin=42,topMargin=34,bottomMargin=42).build(story,onFirstPage=footer,onLaterPages=footer);w=PdfWriter();w.append(str(front))
for f in sorted((R/'figures').glob('*.pdf')):w.append(str(f))
w.add_metadata({'/Title':'Ground Velocity and Longer Waypoint Flights'});w.write(str(R/'GROUND_VELOCITY.pdf'))
gallery=''.join(f'<section><a href="figures/{f.stem}.pdf"><img loading="lazy" src="figures/{f.name}" alt="{f.stem}"></a></section>' for f in sorted((R/'figures').glob('*.png')))
(R/'REPORT.html').write_text('''<!doctype html><html lang="en"><meta charset="utf-8"><meta name="viewport" content="width=device-width,initial-scale=1"><title>Ground velocity and longer flights</title><style>body{font:16px/1.6 system-ui;color:#193548;background:#f2f6f8;margin:0}main{max-width:1300px;margin:auto;padding:30px}p{max-width:100ch}table{border-collapse:collapse;width:100%;background:white;font-size:14px;margin:20px 0}td,th{padding:8px;border:1px solid #c8d6df;text-align:left}th{background:#e4eef2}img{width:100%;height:auto}section{background:white;padding:14px;margin:25px 0}a{color:#087f93}.scroll{overflow:auto}</style><main><p><a href="GROUND_VELOCITY.pdf">PDF report</a> · <a href="METHOD.md">Full method</a> · <a href="results/summary.csv">Main results CSV</a> · <a href="results/launch_calibration_summary.csv">Launch calibration CSV</a> · <a href="verification.json">Checks</a></p>'''+''.join(parts)+gallery+'<h2>All main results</h2><div class="scroll">'+allm.round(3).to_html(index=False)+'</div></main></html>')
print('Report pages',len(PdfReader(R/'GROUND_VELOCITY.pdf').pages),flush=True)
