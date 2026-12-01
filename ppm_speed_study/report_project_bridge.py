from pathlib import Path
import html,json,math,shutil
import numpy as np,pandas as pd
from reportlab.platypus import SimpleDocTemplate,Paragraph,Table,TableStyle,Spacer,PageBreak,Image
from reportlab.lib.styles import getSampleStyleSheet
from reportlab.lib import colors
P=Path(__file__).resolve().parent;R=P/'project_filter_bridge';s=pd.read_csv(R/'summary.csv');c=pd.read_csv(R/'convergence.csv');a=pd.read_csv(R/'all_runs.csv');v=json.loads((R/'verification.json').read_text());assert v['main_runs']==400
styles=getSampleStyleSheet();styles['BodyText'].fontSize=9;styles['BodyText'].leading=12;styles['BodyText'].spaceAfter=8;story=[];web=[]
def para(t):story.append(Paragraph(html.escape(t),styles['BodyText']));web.append('<p>'+html.escape(t)+'</p>')
def title(t):story.append(Paragraph(t,styles['Title']));web.append('<h1>'+html.escape(t)+'</h1>')
def head(t):story.append(Paragraph(t,styles['Heading2']));web.append('<h2>'+html.escape(t)+'</h2>')
def page():story.append(PageBreak())
def num(x):return f'{x:.0f}' if np.isfinite(x) else 'Unbounded'
def table(headers,rows,widths):
    data=[[Paragraph(html.escape(str(x)),styles['BodyText']) for x in row] for row in [headers]+rows];t=Table(data,colWidths=widths,repeatRows=1);t.setStyle(TableStyle([('BACKGROUND',(0,0),(-1,0),colors.HexColor('#e5f0f0')),('GRID',(0,0),(-1,-1),.3,colors.HexColor('#c7d4d5')),('VALIGN',(0,0),(-1,-1),'TOP'),('TOPPADDING',(0,0),(-1,-1),5),('BOTTOMPADDING',(0,0),(-1,-1),5)]));story.extend([t,Spacer(1,9)]);web.append(pd.DataFrame(rows,columns=headers).to_html(index=False))
def fig(name,width,height):story.append(Image(str(R/'figures'/name),width=width,height=height));web.append('<img src="figures/'+name+'">')
title('Project filter on the PPM missions');para('5 km closed-loop comparison | 28 November 2026 | 400 new flights and 80 particle-count checks')
para('The older project filter improves typical accuracy on these missions, but does not reproduce a 20-30 m median destination miss. The physical world, PPM receiver and routes are held fixed. Each estimator steers its own aircraft. No settings were selected to reach a target accuracy.')
head('Actual distance from B')
rows=[]
for aid,aname in [('air','Airspeed + wind'),('ground_body','Body ground velocity')]:
 for case,hname in [('Lite buffer','Lite'),('Toroid 1 Hz buffer','Toroid 1 Hz')]:
  for est,label in [('Current filter, 4096','Current'),('Project filter, 6000','Project')]:
   r=s[s.aiding.eq(aid)&s.case.eq(case)&s.estimator.eq(est)].iloc[0];rows.append([aname,hname,label,num(r.median_m),num(r.p95_m),f'{r.within30:.0%}',f'{r.within100:.0%}'])
table(['Aiding','Head','Filter','Median m','95th m','B <=30 m','B <=100 m'],rows,[111,62,52,55,55,70,70])
para('Each row contains the same 100 mission IDs. The score is true aircraft distance to B when the estimate first enters the 20 m arrival circle. Missing arrivals remain in every denominator and are assigned infinity for inclusive percentiles. These are separate estimator flights, not repeated samples of the same aircraft path.')
para('A 60 m median means about half the missions end closer than 60 m, not that the drone stays inside a 60 m bound. A successful onboard arrival declaration is not evidence that the true aircraft has reached B.')
page();title('Distribution across all missions');fig('endpoint_cdf.png',500,350)
para('Each curve is an empirical cumulative distribution from 100 missions. The vertical guide marks 30 m. Values beyond 500 m and missing arrivals are retained in statistics but not shown on the horizontal axis. Curves are not smoothed into extra simulated evidence.')
head('Confidence and unsupported outcomes')
rows=[]
for aid,aname in [('air','Airspeed + wind'),('ground_body','Body ground velocity')]:
 for case,hname in [('Lite buffer','Lite'),('Toroid 1 Hz buffer','Toroid')]:
  r=s[s.aiding.eq(aid)&s.case.eq(case)&s.estimator.eq('Project filter, 6000')].iloc[0];rows.append([aname,hname,f'{int(r.arrivals)}/100',f'{r.coverage:.1%}',f'{num(r.median_ci_low)}-{num(r.median_ci_high)}',num(r.used_median)])
table(['Aiding','Head','Arrivals','95% region coverage','Median 95% interval (m)','Readings median'],rows,[111,52,65,94,89,64])
para('Coverage is average within-flight coverage of the local 95% particle radius, sampled at 1 Hz. It is not a probability of finding an unknown start. Median intervals use geographic-block bootstrap resampling; they omit hardware/model uncertainty and numerical approximation uncertainty. Unsupported height means truth left the 0-40 m continuation range, not that the aircraft crashed.')
page();title('More particles');fig('convergence.png',500,200)
rows=[]
for _,r in c.iterrows():rows.append(['Airspeed + wind' if r.aiding=='air' else 'Body ground velocity','Lite' if r['case'].startswith('Lite') else 'Toroid',num(r.median_6000),num(r.median_20000),num(r.median_abs_change),num(r.max_abs_change)])
table(['Aiding','Head','6,000 median m','20,000 median m','Median absolute change m','Largest change m'],rows,[111,52,75,75,85,77])
para('These are the same first 20 predefined mission IDs at each particle count, not the full 100-mission cohort. A point on the diagonal has unchanged destination miss. Off-diagonal points include the changed control trajectory and measurements caused by the estimator. This is a closed-loop numerical sensitivity test, not a common-observation replay.')
para('Particle count alone is not proof of a physical limit. Stable median accuracy does not establish that the tails are converged; changes between counts include Monte Carlo variation. Keep the raw paired scores when judging individual failures.')
head('What this establishes')
para('The estimator matters, but switching to this project implementation does not by itself demonstrate a 20-30 m waypoint result on the current error model. Two-axis body ground velocity avoids wind integration, while still depending on heading, scale, height and magnetic-map quality. Better aiding and calibration remain testable hypotheses, not performance promises. This 5 km comparison does not validate a 100 km claim.')
page();title('What was held fixed')
para('The same real GSI anomaly map, 100 sites, 5 km commands, 25 m/s airspeed, initial GNSS error, wind, gyro, sensor errors, unresolved magnetic field and PPM waveform model were reused. The start is known approximately; this is local tracking. Platform magnetic interference is excluded. Toroid hardware remains unbuilt and its receiver figures are model values.')
para('Lite produces one reading every 4.6 s, with a 1 s record and a 0.6 s processing delay. Toroid runs at 1 Hz with a 0.55 s record. Buffered white error is 0.5 nT and 10 nT respectively. Motion during recording, orientation-dependent signal strength, residual rotation and quality rejection remain enabled. The estimator backprojects using its measured motion to the three weighted portions of the recording window; it never receives the true recording position.')
head('What changed')
para('The original WindPF and GroundPF classes and their RBPF base were imported without editing their source. They retain the ten-state linear field-error model, native heading/scale/wind priors, 1 m roughening and untempered likelihood. Grid recovery is off, matching the original ground-sensor configuration. The adapter supplies current-study field covariance, reading noise and delayed measurements, and correctly handles fractional time steps. The current comparator models some states differently, including explicit height-bias particles. This compares complete estimators, not particle count alone.')
para('The original presentation simulator used a true-route-controlled open-loop trajectory. Here the project estimator steers the aircraft through the current flight controller. Therefore earlier in-flight/final position-estimation errors cannot be substituted for the actual miss at B reported here.')
head('Verification and files')
para('Adapter prediction matches the native predictor exactly at 1 s. Zero-delay map and likelihood arithmetic, delayed-motion rotation signs, and unchanged dead-reckoning/oracle controls pass. All 400 main and 80 higher-count rows are unique. Original source hashes were verified after runs. Neither confidence calibration nor agreement between two simulators is field validation.')
para('METHOD.md contains exact assumptions. PLAN.json and verification.json retain the frozen design and checks. all_runs.csv, summary.csv, paired_changes.csv, convergence.csv and paired_convergence.csv retain every score. results/ contains per-mission output and traces for the first predefined site. Existing study inputs and results were preserved.')
def footer(canvas,doc):
 canvas.saveState();canvas.setFont('Helvetica',8);canvas.setFillColor(colors.HexColor('#66777b'));canvas.drawString(40,24,'PPM project-filter comparison | simulated performance');canvas.drawRightString(555,24,str(doc.page));canvas.restoreState()
SimpleDocTemplate(str(R/'PROJECT_FILTER.pdf'),pagesize=(595.28,841.89),rightMargin=40,leftMargin=40,topMargin=38,bottomMargin=40).build(story,onFirstPage=footer,onLaterPages=footer)
(R/'REPORT.html').write_text('<!doctype html><meta charset="utf-8"><title>Project filter comparison</title><style>body{font:16px/1.55 system-ui;max-width:1040px;margin:50px auto;color:#183138}table{border-collapse:collapse;font-size:14px}td,th{padding:10px;border:1px solid #ccd7d9;text-align:left}th{background:#e5f0f0}img{width:100%;height:auto}h1{margin-top:50px}</style>'+''.join(web))
snap=R/'source_snapshot';snap.mkdir(exist_ok=True)
for path in json.loads((R/'PLAN.json').read_text())['source_sha256']:
 p=Path(path);shutil.copy2(p,snap/p.name)
print('Report written')
