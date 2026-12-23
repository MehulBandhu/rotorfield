"""Flight46-only diagnostic and reference-adjusted survey comparison; no fitting."""
from pathlib import Path
from datetime import datetime,timezone
import json,hashlib,inspect
import numpy as np
import pandas as pd
import ppigrf
from pyproj import Geod
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.ticker import AutoMinorLocator

ROOT=Path(__file__).resolve().parent;O=ROOT/'flight46_check';O.mkdir(exist_ok=True)
model_file=ROOT/'results/flight47_frozen_models.json';modelhash=hashlib.sha256(model_file.read_bytes()).hexdigest()
package=json.loads((ROOT/'results/calibration_package.json').read_text());c=package['baseline_38'];e=package['selected_residual_47']
d=pd.read_csv(ROOT/'gps_diagnostic/flight_46_native_gps_field.csv');a=pd.read_csv(ROOT/'gps_diagnostic/flight_46_1s_gps_field.csv')
full=pd.read_csv(ROOT/'results/flight_46_native.csv');q=pd.read_csv(ROOT/'height_comparison_all/flight_46_2s_windows.csv')
assert not q.passes_relaxed.any()
# The candidate is selected by the previously defined telemetry score, before survey values enter.
best=q[(q.height_m>=2)].sort_values(['threshold_ratio','height_m'],ascending=[True,False]).iloc[0]
assert best.start_s==76 and best.end_s==78
rows=[]
periods=[(45,48,'Near-launch high readings'),(49,50,'Sharp magnetic dip'),(54,74,'Outbound moving segment'),
 (76,78,'Closest hover candidate; current screen failed'),(80,82,'Highest 2 s interval; screen failed'),
 (92,94,'Late candidate; screen failed'),(98,101,'Return near launch')]
for lo,hi,label in periods:
 s=d[d.t.between(lo,hi,inclusive='left')]
 rows.append(dict(label=label,start_s=lo,end_s=hi,n=len(s),height_m=float(s.height_m.median()),
  field_nt=float(s.native_corrected_total_nt.mean()),native_sd_nt=float(s.native_corrected_total_nt.std(ddof=1)),
  latitude=float(s.latitude.median()),longitude=float(s.longitude.median()),gps_hacc_m=float(s.gps_hacc_m.median()),
  horizontal_from_takeoff_m=float(np.hypot(s.right_m.median(),s.forward_m.median())),
  gps_speed_m_s=float(s.gps_speed_m_s.median()),current_a=float(s.discharge_a.median()),current_sd_a=float(s.discharge_a.std(ddof=1)),
  heading_relative_deg=float(np.degrees(np.angle(np.exp(1j*np.radians(s.heading_relative_takeoff_deg)).mean()))),
  roll_deg=float(s.roll_deg.median()),pitch_deg=float(s.pitch_deg.median()),
  gyro_rms_deg_s=float(np.sqrt(np.mean(s.gyro_norm_deg_s**2)))))
events=pd.DataFrame(rows);events.to_csv(O/'event_comparison.csv',index=False)

# Verify raw pairs and compare frozen static alternatives, with no new coefficients.
raw=pd.read_csv(ROOT/'input/flight_0046/mmc5983.csv');assert np.all(np.diff(raw.seq)==1)
assert np.all(raw.pol.to_numpy()[1:]*raw.pol.to_numpy()[:-1]==-1)
assert raw[['x','y','z']].ge(0).all().all() and raw[['x','y','z']].lt(2**18).all().all()
signed=raw.pol.to_numpy()[:,None]*(raw[['x','y','z']].to_numpy()-131072)*6.103515625/1000
np.testing.assert_allclose(signed.reshape(-1,2,3).mean(axis=1),full[['bx_ut','by_ut','bz_ut']],atol=1e-12)
v=d[['bx_ut','by_ut','bz_ut']].to_numpy();old=np.linalg.norm((v-np.array(c['offset_ut']))@np.array(c['matrix']).T,axis=1)*1000
models=json.loads(model_file.read_text());w=np.array(models['ellipsoid47']['parameters'])
L=np.array([[np.exp(w[3]),w[5],w[6]],[0,np.exp(w[4]),w[7]],[0,0,np.exp(-w[3]-w[4])]])
static47=np.linalg.norm((v-w[:3])@L.T,axis=1)*1000
alternatives=[]
for lo,hi,label in periods:
 mask=d.t.between(lo,hi,inclusive='left').to_numpy()
 alternatives.append(dict(label=label,start_s=lo,end_s=hi,ellipsoid38_nt=float(old[mask].mean()),
  selected_residual47_nt=float(d.native_corrected_total_nt[mask].mean()),powered_ellipsoid47_nt=float(static47[mask].mean())))
pd.DataFrame(alternatives).to_csv(O/'frozen_calibration_comparison.csv',index=False)

lo,hi=best.start_s,best.end_s;s=d[d.t.between(lo,hi,inclusive='left')];mid=float(s.t_mono.median())
sys=pd.read_csv(ROOT/'input/flight_0046/mav/SYSTEM_TIME.csv');sys=sys[sys.time_unix_usec>1e15]
assert sys.t_mono.min()<mid<sys.t_mono.max()
utc=float(np.interp(mid,sys.t_mono,sys.time_unix_usec/1e6));date=datetime.fromtimestamp(utc,timezone.utc).replace(tzinfo=None)
g=pd.read_csv(ROOT/'input/flight_0046/mav/GPS_RAW_INT.csv').drop_duplicates('time_usec')
g=g[(g.fix_type>=3)&(g.alt_ellipsoid!=0)&g.t_mono.between(s.t_mono.min(),s.t_mono.max())];assert len(g)>=5
lat,lon=float(s.latitude.median()),float(s.longitude.median());ell=float(g.alt_ellipsoid.median()/1e6)
igrf=float(np.linalg.norm([b.item() for b in ppigrf.igrf(lon,lat,ell,date)]));measured=float(s.native_corrected_total_nt.mean());delta=measured-igrf
near=pd.read_csv(ROOT/'confidence_audit/nearest_downloaded_survey_points.csv');near=near[near.flight==46].copy()
geod=Geod(ellps='WGS84');_,_,dist=geod.inv(np.full(len(near),lon),np.full(len(near),lat),near.geometry_lon.to_numpy(),near.geometry_lat.to_numpy())
near['distance_to_candidate_m']=dist;near['drone_F_minus_igrf_nt']=delta;near['difference_from_survey_anomaly_nt']=delta-near.magnetic_a
near=near.sort_values('distance_to_candidate_m');near.to_csv(O/'nearby_survey_comparison.csv',index=False)
reference=dict(start_s=float(lo),end_s=float(hi),passes_relaxed=False,failed=best.failed,
 height_m=float(s.height_m.median()),field_nt=measured,native_sd_nt=float(s.native_corrected_total_nt.std(ddof=1)),
 latitude=lat,longitude=lon,gps_hacc_m=float(s.gps_hacc_m.median()),gps_ellipsoid_m=ell*1000,
 utc=date.isoformat()+'Z',igrf14_nt=igrf,drone_F_minus_igrf_nt=delta,
 nearest_survey_anomaly_nt=float(near.magnetic_a.iloc[0]),nearest_survey_distance_m=float(near.distance_to_candidate_m.iloc[0]),
 second_survey_anomaly_nt=float(near.magnetic_a.iloc[1]),second_survey_distance_m=float(near.distance_to_candidate_m.iloc[1]))

plt.rcParams.update({'font.family':'sans-serif','font.sans-serif':['Helvetica','Arial','DejaVu Sans'],'font.size':9,
 'axes.labelsize':10,'axes.titlesize':10,'xtick.direction':'in','ytick.direction':'in','xtick.top':True,'ytick.right':True,'svg.fonttype':'none'})
fig,axes=plt.subplots(3,1,sharex=True,figsize=(8,5.3),gridspec_kw={'hspace':.1})
axes[0].plot(d.t,d.native_corrected_total_nt,c='#bbbbbb',lw=.45,label='All native paired readings')
axes[0].plot(a.t,a.mean_nt,c='#0072B2',lw=1,label='1 s scalar mean');axes[0].set_ylabel('Field (nT)')
axes[0].ticklabel_format(axis='y',style='plain',useOffset=False);axes[0].legend(frameon=False,fontsize=7.5,loc='lower right')
axes[0].set_title('Flight 46: magnetic readings, height and movement',loc='left',pad=10)
axes[1].plot(d.t,d.height_m,c='#D55E00',lw=.8);axes[1].set_ylabel('Height (m)');axes[1].set_ylim(bottom=0)
axes[2].plot(a.t,a.horizontal_from_takeoff_m,c='#222222',lw=1);axes[2].set_ylabel('Horizontal\ndistance (m)');axes[2].set_ylim(bottom=0)
for ax in axes:
 ax.axvspan(49,50,color='#CC79A7',alpha=.18,lw=0);ax.axvspan(76,78,color='#009E73',alpha=.12,lw=0)
 ax.set_xlim(40,106);ax.xaxis.set_minor_locator(AutoMinorLocator());ax.yaxis.set_minor_locator(AutoMinorLocator())
axes[2].set_xlabel('Time from recording start (s)');fig.subplots_adjust(left=.12,right=.98,bottom=.11,top=.92)
for ext in ['png','svg']:fig.savefig(O/f'flight46_field_height_position.{ext}',dpi=210)
plt.close(fig)

assessment={'frozen_model_sha256':modelhash,'raw_checks':'10344 raw readings,5172 disjoint pairs, contiguous sequence, alternating polarity,18bit ADC bounds verified; no fit/refit or data adjustment.',
 'stability':'Zero original strict quiet windows and zero relaxed2s hover windows. Best predefined telemetry score is76–78s; current SD1.071A exceeds0.8A. Highest2s interval80–82s also fails.',
 'selected_diagnostic_candidate':reference,'event_periods':events.to_dict('records'),
 'interpretation':['Large initial drop is retained in native paired scalar readings and all frozen calibration alternatives. The vector-filter-order effect is less than8nT in46 and cannot explain the roughly500nT 1s swing.',
 'Position, height and attitude change together. Ground/cultural gradients, motor/current effects and calibration mismatch cannot be separated from this flight alone.',
 'Nearest survey stations are about0.7–0.8km away and disagree with each other by about229nT. Nearest-point agreement alone is not validation; no interpolation or field offset fitted.',
 'No stable highest-point magnetic value certified. Hardware unchanged for46 remains assumed, not explicitly confirmed.']}
(O/'assessment.json').write_text(json.dumps(assessment,indent=2))
table=near[['gid','distance_to_candidate_m','observed_m','igrf_nt','magnetic_a','difference_from_survey_anomaly_nt']]
html='''<!doctype html><html lang="en"><meta charset="utf-8"><meta name="viewport" content="width=device-width,initial-scale=1"><title>Flight46 check</title><style>body{font:16px/1.65 Helvetica,Arial,sans-serif;max-width:1000px;margin:40px auto;padding:0 20px;color:#222}img{width:100%}table{display:block;overflow:auto;border-collapse:collapse;font-size:13px}td,th{padding:6px;border-bottom:1px solid #bbb;text-align:right}a{color:#0072b2}</style><body><h1>Flight46 check</h1><p>Same frozen Flight38 ellipsoid + static residual TL47. Native scalar readings and non-overlapping1s averages. No outlier rejection, magnetic-field alignment or calibration refit.</p><p><b>No qualifying quiet hover.</b> Available raw samples pass sequence, polarity and ADC checks. Recording reaches5.43m but every2s interval fails at least one existing relaxed hover criterion. Closest candidate76–78s fails current stability; it is not an accepted field reference.</p><img src="flight46_field_height_position.png"><p>Pink:49–50s sharp dip. Green:76–78s closest telemetry candidate, still screen failed.</p>'''+events[['label','start_s','end_s','height_m','field_nt','native_sd_nt','horizontal_from_takeoff_m','gps_speed_m_s']].to_html(index=False,border=0,float_format=lambda x:f'{x:.2f}')+f'''<h2>Reference-adjusted survey check</h2><p>76–78s: height{reference['height_m']:.2f}m, mean{measured:,.1f}nT, within-window SD{reference['native_sd_nt']:.1f}nT. IGRF14 at controller UTC{reference['utc']} and GPS ellipsoid height is{igrf:,.1f}nT. Provisional F−IGRF={delta:+.1f}nT. GPS{lat:.7f},{lon:.7f}, reported horizontal accuracy{reference['gps_hacc_m']:.2f}m.</p>'''+table.to_html(index=False,border=0,float_format=lambda x:f'{x:.2f}')+'''<p>The two closest survey anomalies differ by about229nT and both stations are hundreds of metres away. Surface heights, dates and exact IGRF versions are unverified. The apparent agreement with the nearest high-anomaly station is not proof of correct calibration at the drone coordinate.</p><h2>Interpretation</h2><p>The dip is sustained across a full1s bin, rather than a lone ADC spike. All frozen static-calibration alternatives retain a large excursion. Filtering rotating vectors before taking their norm contributes less than8nT here, so it cannot account for this swing. Position, height, tilt and motor state remain confounded. This flight is useful for diagnosing interference and spatial sensitivity, with insufficient evidence for a trusted absolute field value.</p><p><a href="../gps_diagnostic/flight_46_gps_topdown.png">Takeoff-facing GPS map</a> · <a href="../gps_diagnostic/flight_46_gps_3d.png">3D GPS/height</a> · <a href="event_comparison.csv">Event data</a> · <a href="nearby_survey_comparison.csv">Survey data</a> · <a href="frozen_calibration_comparison.csv">Alternative frozen calibrations</a> · <a href="assessment.json">Full assessment</a></p></body></html>'''
(O/'index.html').write_text(html)
assert modelhash==hashlib.sha256(model_file.read_bytes()).hexdigest()
print(events.round(3).to_string(index=False));print('REFERENCE',json.dumps(reference));print('SURVEY',table.round(3).to_string(index=False));print('PASS: raw reconstruction matches originals; model unchanged; candidate selected by prior telemetry score; no co-located-survey or stable-hover claim.')
