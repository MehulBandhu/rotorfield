"""Readable mission tables, limits and native figures for the field-use scenario."""
from pathlib import Path
import html,json,math
import pandas as pd
from reportlab.platypus import SimpleDocTemplate,Paragraph,Table,TableStyle,Spacer,PageBreak
from reportlab.lib.styles import getSampleStyleSheet
from reportlab.lib import colors
from pypdf import PdfWriter,PdfReader
P=Path(__file__).resolve().parent;R=P/'field_operation';(R/'tmp').mkdir(exist_ok=True)
assert json.loads((R/'results/verification.json').read_text())['software_and_data_checks_passed']
s=pd.read_csv(R/'results/summary.csv');interval=pd.read_csv(R/'results/paired_intervals.csv');names={'Lite buffer':'PPM-Lite','Toroid 0.5 Hz buffer':'Toroid 0.5 Hz','Toroid 1 Hz buffer':'Toroid 1 Hz','Toroid 2 Hz buffer':'Toroid 2 Hz','dr':'DR only','truth':'Oracle'};order=list(names)
def fmt(x):return f'{x:,.0f}' if math.isfinite(float(x)) else 'Unbounded'
def pct(x):return f'{100*x:.0f}%'
style=getSampleStyleSheet();style['BodyText'].fontSize=10;style['BodyText'].leading=14;style['BodyText'].spaceAfter=10;style['Heading2'].keepWithNext=True
story=[];parts=[]
def title(t):story.append(Paragraph(t,style['Title']));parts.append('<h1>'+html.escape(t)+'</h1>')
def head(t):story.append(Paragraph(t,style['Heading2']));parts.append('<h2>'+html.escape(t)+'</h2>')
def para(t):story.append(Paragraph(html.escape(t),style['BodyText']));parts.append('<p>'+html.escape(t)+'</p>')
def table(headers,rows):
 data=[[Paragraph(html.escape(str(v)),style['BodyText']) for v in row] for row in [headers]+rows];t=Table(data,colWidths=[88]+[423/(len(headers)-1)]*(len(headers)-1),repeatRows=1);t.setStyle(TableStyle([('BACKGROUND',(0,0),(-1,0),colors.HexColor('#e7eff3')),('GRID',(0,0),(-1,-1),.25,colors.HexColor('#cad5dc')),('VALIGN',(0,0),(-1,-1),'TOP'),('TOPPADDING',(0,0),(-1,-1),4),('BOTTOMPADDING',(0,0),(-1,-1),2)]));story.extend([t,Spacer(1,10)]);parts.append(pd.DataFrame(rows,columns=headers).to_html(index=False))
def mission_table(speed,profile):
 g=s[s.speed.eq(speed)&s.profile.eq(profile)].set_index('case').loc[order]
 return [[names[k],fmt(r.flight_error_median_m),fmt(r.home_median_m),fmt(r.home_p95_m),pct(r.joint_within100)] for k,r in g.iterrows()]
title('Magnetic navigation in a field-use scenario')
para('Simulation | 27 November 2026 | 100 fixed mission sites, 2,400 mission runs')
head('What the earlier 50 m number meant')
para('It was a median endpoint position error in a favorable known-start, prescribed-path experiment. It was not an overall real-field navigation accuracy. The regional animation was a different acquisition problem with numerical sensitivity, so it cannot simply be called one bad outlier from the 50 m ensemble.')
head('How this run operates')
para('The aircraft begins in cruise with a GNSS fix uncertain by 5 m per horizontal axis. GNSS then disappears. It flies to a point about 5 km away and returns, using only estimated position, airspeed, heading, wind and height. The true path depends on earlier estimates and determines the next sensor reading. There is no post-launch GNSS ground speed, true-wind feed, base station, free hover or position reset.')
para('Wind includes a random steady 0-8 m/s, 1 m/s slow variation and 0.5 m/s gusts. Airspeed scale uncertainty is 2%; initial heading uncertainty is 2 degrees. The reference gyro scenario is 10 degrees/hour with 0.35 degree/sqrt(hour) random walk; the stress case uses 100 degrees/hour while the filter keeps its reference prior. These are explicit aiding scenarios, not specifications measured on the user aircraft.')
para('The modeled aircraft has a 25-degree bank limit and 20-degree/s roll limit. Guidance runs every 0.1 s. It follows indicated barometric height with unknown 5 m bias, nominally 20 m above the survey surface. Map height prediction uses the measured barometer and an estimated height bias. The planar height model is not a terrain-following validation.')
para('Each sensor uses its full polarization, recording and availability cycle while moving. A decaying precession signal is generated along the actual recording path and a reference frequency estimator processes it. Fixed tuning windows, a vertical coil-mount scenario, orientation-dependent signal strength and residual gyro rotation error are included. The current Pico firmware and toroid receiver are unconfirmed; this is a receiver-model scenario.')
head('What is scored')
para('Position error is scored through the flight on common 0.1 s ticks, not just at the endpoint. True destination miss and true return-to-launch miss are scored when the onboard estimate declares arrival. Declaration does not mean actual success. Failure to arrive, leaving the map and unsupported height remain in all 100-mission denominators. The 95th percentile of home miss is unbounded if too many missions do not return.')
story.append(PageBreak());title('Mission results')
headers=['Navigator','Typical flight error (m)','Home miss median (m)','Home miss P95 (m)','Both goals within 100 m']
head('25 m/s, reference aiding');table(headers,mission_table(25,'reference'))
head('25 m/s, stress');table(headers,mission_table(25,'stress'))
para('Typical flight error is the median across 100 per-flight median position errors. Home miss includes uncertainty in the original GNSS launch fix. Both-goals success requires actual destination and home errors within 100 m, counting every nonarrival as failure. All instruments share mission site, plan, wind and field seeds; their flown paths and durations differ.')
para('Stress also doubles unresolved-field amplitude, strengthens temporal drift, removes 30% of readings and adds 10% heavy-tailed outliers. These are stress assumptions, not measured occurrence rates.')
story.append(PageBreak());title('What can be concluded')
head('Confidence and numerical sensitivity')
g=s[s.speed.eq(25)&s['case'].isin(order[:4])];table(['Sensor / profile','95% region coverage','Median good readings','Declared returns / 100'],[[names[r.case]+' / '+r.profile,pct(r.coverage95),fmt(r.median_readings),str(r.declared_complete)] for r in g.itertuples()])
para('A reported 95% radius is not a validated accuracy bound. Compare its empirical coverage against 95%, and inspect the numerical checks at 2,048, 4,096, 8,192 and 16,384 particles. No cloud size is selected because it performs best. Sensor rankings remain conditional on these assumptions and numerical adequacy.')
head('What is verified, and what is still missing')
para('Software checks cover timing, past-only recording quadrature, map-height interpolation, deterministic repeatability, spatial-field revisits, complete trial counts and oracle guidance. Software correctness does not validate an aircraft or magnetometer. The 15, 25 and 60 m/s cases assume those airspeeds are inside the selected airframe envelope; takeoff, landing, full 6-DOF aerodynamics and terrain following are not simulated. Navigation computation assumes an adequate processor; execution and memory limits on the intended flight hardware are unvalidated.')
para('Platform magnetic interference remains excluded under the original study scope. Signal relaxation, calibration-noise decomposition, receiver quality rules and mount geometry are model assumptions. Deployed Pico source, actual IMU/aiding calibration and synchronized flight recordings are needed before claiming real-field accuracy. Existing PPM ground logs outside this GSI map cannot provide that validation.')
para('Reference gyro scale: Analog Devices ADIS16470 datasheet (8 degrees/hour in-run stability; 0.34 degree/sqrt(hour) angular random walk). The scenario is not a full ADIS16470 model: https://www.analog.com/media/en/technical-documentation/data-sheets/ADIS16470.pdf .')
def footer(c,d):c.setFont('Helvetica',8);c.drawString(42,24,'Conditional simulation | GNSS at start only | No platform magnetic field');c.drawRightString(553,24,str(d.page))
front=R/'tmp/front.pdf';SimpleDocTemplate(str(front),leftMargin=42,rightMargin=42,topMargin=34,bottomMargin=42).build(story,onFirstPage=footer,onLaterPages=footer)
w=PdfWriter();w.append(str(front));figs=sorted((R/'figures').glob('*.pdf'))
for p in figs:w.append(str(p))
w.add_metadata({'/Title':'Magnetic Navigation - Field-Use Simulation'});w.write(str(R/'FIELD_OPERATION.pdf'))
gallery=''.join(f'<section><h2>{p.stem.replace("_"," ")}</h2><a href="figures/{p.name}"><img src="figures/{p.stem}.png" loading="lazy" alt="{p.stem}"></a></section>' for p in figs)
full=s.copy();full['case']=full.case.map(names);full=full[['case','speed','profile','n','flight_error_median_m','out_median_m','out_p95_m','home_median_m','home_p95_m','joint_within100','coverage95','declared_complete','height_unsupported','timeout','elapsed_s']].round(2)
(R/'REPORT.html').write_text('''<!doctype html><html lang="en"><meta charset="utf-8"><meta name="viewport" content="width=device-width,initial-scale=1"><title>Field-use magnetic navigation</title><style>body{font:16px/1.6 system-ui;color:#173447;background:#f4f7f9;margin:0}main{max-width:1150px;margin:auto;padding:28px}p{max-width:96ch}table{border-collapse:collapse;width:100%;background:white;font-size:14px;margin:20px 0}td,th{padding:8px;border:1px solid #ccd6de;text-align:left}th{background:#e7eff3}img,video{max-width:100%;height:auto}section{background:white;padding:18px;margin:24px 0}.scroll{overflow:auto}a{color:#006d8d}</style><main><p><a href="FIELD_OPERATION.pdf">PDF report</a> | <a href="METHOD.md">Method</a> | <a href="results/verification.json">Checks</a></p><video controls preload="metadata" poster="presentation/preview_29.png" src="presentation/field_navigation.mp4"></video>'''+''.join(parts)+'<h2>All speeds</h2><div class="scroll">'+full.to_html(index=False)+'</div>'+gallery+'</main></html>')
print('Report pages:',len(PdfReader(R/'FIELD_OPERATION.pdf').pages))
