"""Unfiltered spatial context and Flight44 event audit in the user's takeoff-facing view."""
from pathlib import Path
import json,hashlib,zipfile
import numpy as np
import pandas as pd
from pyproj import Transformer
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.colors import Normalize
from matplotlib.ticker import AutoMinorLocator,ScalarFormatter

ROOT=Path(__file__).resolve().parent;O=ROOT/'gps_diagnostic';O.mkdir(exist_ok=True)
package=json.loads((ROOT/'results/calibration_package.json').read_text());c=package['baseline_38'];e=package['selected_residual_47']
modelhash=hashlib.sha256((ROOT/'results/flight47_frozen_models.json').read_bytes()).hexdigest()
plt.rcParams.update({'font.family':'sans-serif','font.sans-serif':['Helvetica','Arial','DejaVu Sans'],'font.size':9,
 'axes.labelsize':10,'axes.titlesize':10,'axes.linewidth':.8,'xtick.direction':'in','ytick.direction':'in',
 'xtick.top':True,'ytick.right':True,'svg.fonttype':'none'})
frames={};DATA={};summaries=[]
def save(fig,name):
 for ext in ['png','svg']:fig.savefig(O/f'{name}.{ext}',dpi=210)
 plt.close(fig)
def formula(v):
 vc=(v-np.array(c['offset_ut']))@np.array(c['matrix']).T
 u=vc/np.linalg.norm(vc,axis=1)[:,None];x,y,z=u.T
 X=np.column_stack([u,40*(x*x-z*z),40*(y*y-z*z),80*x*y,80*x*z,80*y*z])
 return 1000*np.linalg.norm(vc,axis=1)-(X-e['reference_feature_mean'])@np.array(e['coefficients'])
for n in [44,45,46,47]:
 d=pd.read_csv(ROOT/f'results/flight_{n}_native.csv');s=json.loads((ROOT/f'results/flight_{n}_summary.json').read_text());lo,hi=s['airborne_span_s']
 ground=d[d.t.between(lo-8,lo-3,inclusive='left')].dropna(subset=['latitude','longitude','yaw'])
 assert len(ground)>100 and ground.discharge_a.median()<2
 psi=float(np.angle(np.exp(1j*ground.yaw).mean()));lat0=float(ground.latitude.median());lon0=float(ground.longitude.median())
 tx=Transformer.from_crs('EPSG:4326',f'+proj=tmerc +lat_0={lat0} +lon_0={lon0} +k=1 +datum=WGS84 +units=m',always_xy=True)
 E,N=tx.transform(d.longitude.to_numpy(),d.latitude.to_numpy())
 d['right_m']=E*np.cos(psi)-N*np.sin(psi);d['forward_m']=E*np.sin(psi)+N*np.cos(psi)
 d['horizontal_from_takeoff_m']=np.hypot(E,N)
 assert np.allclose([np.sin(psi)*np.cos(psi)-np.cos(psi)*np.sin(psi),np.sin(psi)**2+np.cos(psi)**2],[0,1],atol=1e-12)
 np.testing.assert_allclose(np.hypot(d.right_m,d.forward_m),d.horizontal_from_takeoff_m,atol=1e-9)
 d['native_corrected_total_nt']=formula(d[['bx_ut','by_ut','bz_ut']].to_numpy())
 d['heading_relative_takeoff_deg']=np.degrees(np.angle(np.exp(1j*(d.yaw-psi))))
 d=d[d.t.between(lo,hi,inclusive='left')].copy();d['bin']=np.floor(d.t).astype(int)
 rows=[]
 for b,z in d.groupby('bin'):
  if len(z)<25 or z.t.max()-z.t.min()<.9 or z.t.diff().max()>.1:continue
  xy=z[['right_m','forward_m']].dropna()
  if len(xy)<.8*len(z):continue
  rows.append(dict(t=b+.5,mean_nt=float(z.native_corrected_total_nt.mean()),sd_nt=float(z.native_corrected_total_nt.std(ddof=1)),
    min_native_nt=float(z.native_corrected_total_nt.min()),max_native_nt=float(z.native_corrected_total_nt.max()),n=len(z),
    right_m=float(xy.right_m.median()),forward_m=float(xy.forward_m.median()),
    height_m=float(z.height_m.median()) if z.height_m.notna().mean()>=.8 else np.nan,
    gps_hacc_m=float(z.gps_hacc_m.median()),latitude=float(z.latitude.median()),longitude=float(z.longitude.median()),
    gps_speed_m_s=float(z.gps_speed_m_s.median()),current_a=float(z.discharge_a.median()),
    roll_deg=float(z.roll_deg.median()),pitch_deg=float(z.pitch_deg.median()),
    heading_relative_takeoff_deg=float(np.degrees(np.angle(np.exp(1j*(z.yaw-psi)).mean()))),
    gyro_rms_deg_s=float(np.sqrt(np.mean(z.gyro_norm_deg_s**2))),
    temperature_c=float(z.temperature_c.median()) if z.temperature_c.notna().any() else np.nan))
 a=pd.DataFrame(rows);a['horizontal_from_takeoff_m']=np.hypot(a.right_m,a.forward_m)
 a.to_csv(O/f'flight_{n}_1s_gps_field.csv',index=False);d.to_csv(O/f'flight_{n}_native_gps_field.csv',index=False)
 frames[n]=dict(initial_ground_interval_s=[lo-8,lo-3],latitude=lat0,longitude=lon0,initial_heading_deg=float(np.degrees(psi)%360),
  ground_heading_circular_sd_deg=float(np.degrees(np.sqrt(-2*np.log(abs(np.exp(1j*ground.yaw).mean()))))),
  median_ground_reported_hacc_m=float(ground.gps_hacc_m.median()))
 norm=Normalize(a.mean_nt.min(),a.mean_nt.max());cmap='viridis'
 # All native GPS samples in the flight envelope are retained as faint context.
 fig,ax=plt.subplots(figsize=(6.5,5.2));ax.plot(d.right_m,d.forward_m,color='#bbbbbb',lw=.55,zorder=1)
 ax.scatter(d.right_m,d.forward_m,s=2,c='#999999',alpha=.10,rasterized=True,zorder=1)
 sc=ax.scatter(a.right_m,a.forward_m,c=a.mean_nt,cmap=cmap,norm=norm,s=23,edgecolor='none',zorder=3)
 ax.scatter(0,0,c='#111111',marker='^',s=65,zorder=5);ax.annotate('Takeoff',(0,0),xytext=(-45,-22),textcoords='offset points',fontsize=8)
 if n==44:
  labels=[(54.5,'54–56 s\n3.9 m'),(122.5,'121–123 s: magnetic peak\n6.2 m'),(141.5,'139–145 s: return\n5.8 m'),(160.5,'158–162 s\n12.9 m')]
  r=a.loc[a.mean_nt.idxmax()]
  ax.add_patch(plt.Circle((r.right_m,r.forward_m),r.gps_hacc_m,fill=False,ls='--',lw=.7,color='#555555',zorder=2))
  ax.text(.02,.98,'Dashed circle: receiver-reported GPS accuracy',transform=ax.transAxes,va='top',fontsize=7.5)
 else:
  labels=[(a.loc[a.mean_nt.idxmax(),'t'],'Largest 1 s mean'),(a.loc[a.mean_nt.idxmin(),'t'],'Smallest 1 s mean')]
 # Label only a few anchors; every recorded native position and complete 1 s mean stays visible.
 for j,(t,label) in enumerate(labels):
  r=a.iloc[int(np.argmin(abs(a.t-t)))];ax.scatter(r.right_m,r.forward_m,s=65,facecolors='none',edgecolors='#222222',lw=.9,zorder=5)
  if n==44:dx,dy=[(-80,15),(-150,25),(10,-10),(20,-10)][j]
  else:
   extreme_y=a.loc[[a.mean_nt.idxmax(),a.mean_nt.idxmin()],'forward_m'].mean()
   dx,dy=8,(18 if r.forward_m>=extreme_y else -32)
  height_label=f'{r.height_m:.1f} m' if np.isfinite(r.height_m) else 'lidar height unavailable'
  text=label if n==44 else f'{label}\n{r.t:.1f} s, {height_label}'
  ax.annotate(text,(r.right_m,r.forward_m),xytext=(dx,dy),textcoords='offset points',fontsize=7.5,
    bbox=dict(facecolor='white',alpha=.8,edgecolor='none',pad=1),arrowprops=dict(arrowstyle='-',color='#555555',lw=.6))
 ax.set_aspect('equal',adjustable='datalim');ax.margins(.23)
 ax.axhline(0,c='#cccccc',lw=.6,zorder=0);ax.axvline(0,c='#cccccc',lw=.6,zorder=0)
 ax.set_title(f'Flight {n}: GPS track and magnetic field',loc='left',pad=10)
 ax.set_xlabel('Right from takeoff (m)');ax.set_ylabel('Forward from takeoff (m)')
 cb=fig.colorbar(sc,ax=ax,pad=.025,fraction=.045);cb.set_label('1 s mean corrected field (nT)');cb.formatter=ScalarFormatter(useOffset=False);cb.update_ticks()
 ax.xaxis.set_minor_locator(AutoMinorLocator());ax.yaxis.set_minor_locator(AutoMinorLocator())
 fig.text(.46,.015,'Top: drone’s initial front · Bottom: behind the drone / your side',ha='center',fontsize=8)
 fig.tight_layout(rect=[0,.035,1,1]);save(fig,f'flight_{n}_gps_topdown')
 # Optional view: same local GPS coordinates with lidar as height, retaining unusual values.
 fig=plt.figure(figsize=(7,5.5));ax=fig.add_subplot(111,projection='3d')
 z=a[a.height_m.notna()];ax.plot(a.right_m,a.forward_m,a.height_m,c='#b0b0b0',lw=.6)
 sc=ax.scatter(z.right_m,z.forward_m,z.height_m,c=z.mean_nt,cmap=cmap,norm=norm,s=18,depthshade=False)
 ax.scatter(0,0,0,c='black',marker='^',s=45)
 ax.set_xlabel('Right (m)',labelpad=7);ax.set_ylabel('Forward (m)',labelpad=7);ax.set_zlabel('Height (m)',labelpad=7)
 ax.set_title(f'Flight {n}: GPS position, height and field',loc='left',pad=14)
 ax.view_init(elev=28,azim=-90);ax.set_zlim(bottom=0);ax.set_box_aspect((1,1,.9))
 cb=fig.colorbar(sc,ax=ax,pad=.09,shrink=.65);cb.set_label('1 s mean corrected field (nT)');cb.formatter=ScalarFormatter(useOffset=False);cb.update_ticks()
 fig.subplots_adjust(left=0,right=.9,bottom=.07,top=.9);save(fig,f'flight_{n}_gps_3d')
 summaries.append(dict(flight=n,native_samples=len(d),native_valid_gps_samples=int(d[['right_m','forward_m']].notna().all(axis=1).sum()),
  plotted_1s_bins=len(a),bins_with_valid_height=int(a.height_m.notna().sum()),
  median_reported_gps_hacc_m=float(d.gps_hacc_m.median()),max_reported_horizontal_displacement_m=float(a.horizontal_from_takeoff_m.max()),
  min_1s_field_nt=float(a.mean_nt.min()),max_1s_field_nt=float(a.mean_nt.max())))
 DATA[n]=(d,a)

# Flight44: event periods compared directly; no spatial model or new correction is fitted.
d,a=DATA[44];periods=[]
for lo,hi,label in [(54,56,'Low hover'),(98,100,'First excursion'),(121,123,'Main magnetic peak'),(139,145,'Return at similar height'),(158,162,'High hover')]:
 z=d[d.t.between(lo,hi,inclusive='left')]
 periods.append(dict(label=label,start_s=lo,end_s=hi,field_nt=float(z.native_corrected_total_nt.mean()),
  native_sd_nt=float(z.native_corrected_total_nt.std(ddof=1)),height_m=float(z.height_m.median()),
  right_m=float(z.right_m.median()),forward_m=float(z.forward_m.median()),
  horizontal_from_takeoff_m=float(np.hypot(z.right_m.median(),z.forward_m.median())),
  current_a=float(z.discharge_a.median()),heading_deg=float((frames[44]['initial_heading_deg']+np.degrees(np.angle(np.exp(1j*np.radians(z.heading_relative_takeoff_deg)).mean())))%360),
  roll_deg=float(z.roll_deg.median()),pitch_deg=float(z.pitch_deg.median()),
  gyro_rms_deg_s=float(np.sqrt(np.mean(z.gyro_norm_deg_s**2))),gps_speed_m_s=float(z.gps_speed_m_s.median()),
  gps_hacc_m=float(z.gps_hacc_m.median()),temperature_c=float(z.temperature_c.median())))
periods=pd.DataFrame(periods);periods.to_csv(O/'flight44_event_comparison.csv',index=False)
peak=a.loc[a.mean_nt.idxmax()];assert 120<peak.t<124
peak_slope=float(np.polyfit(a.loc[a.t.between(peak.t-1,peak.t+1),'t'],a.loc[a.t.between(peak.t-1,peak.t+1),'height_m'],1)[0])
assert peak_slope<0

fig,axes=plt.subplots(3,1,sharex=True,figsize=(8,5.5),gridspec_kw={'hspace':.09})
axes[0].plot(d.t,d.native_corrected_total_nt,c='#bbbbbb',lw=.4,label='All native paired readings')
axes[0].plot(a.t,a.mean_nt,c='#0072B2',lw=1,label='1 s mean');axes[0].set_ylabel('Field (nT)');axes[0].legend(frameon=False,fontsize=7.5,loc='upper left')
axes[0].ticklabel_format(axis='y',style='plain',useOffset=False);axes[0].set_title('Flight 44: magnetic excursion and movement',loc='left',pad=10)
axes[1].plot(d.t,d.height_m,c='#D55E00',lw=.7);axes[1].set_ylabel('Height (m)')
axes[2].plot(a.t,a.horizontal_from_takeoff_m,c='#333333',lw=1);axes[2].set_ylabel('Horizontal\ndistance (m)');axes[2].set_xlabel('Time from recording start (s)')
for ax in axes:
 ax.axvspan(121,123,color='#CC79A7',alpha=.18,lw=0);ax.axvspan(139,145,color='#009E73',alpha=.1,lw=0)
 ax.set_xlim(39,192);ax.xaxis.set_minor_locator(AutoMinorLocator());ax.yaxis.set_minor_locator(AutoMinorLocator())
axes[1].set_ylim(bottom=0);axes[2].set_ylim(bottom=0)
fig.subplots_adjust(left=.12,right=.98,bottom=.11,top=.92);save(fig,'flight44_field_height_position')

# Current and attitude remain separately inspectable without implying causation.
fig,axes=plt.subplots(3,1,sharex=True,figsize=(8,5),gridspec_kw={'hspace':.10})
axes[0].plot(d.t,d.discharge_a,c='#b0b0b0',lw=.5);axes[0].plot(a.t,a.current_a,c='#222222',lw=.9);axes[0].set_ylabel('Current (A)')
axes[1].plot(a.t,a.heading_relative_takeoff_deg,c='#0072B2',lw=.8);axes[1].set_ylabel('Heading from\ninitial front (deg)')
axes[2].plot(a.t,a.roll_deg,c='#0072B2',lw=.8,label='Roll');axes[2].plot(a.t,a.pitch_deg,c='#D55E00',lw=.8,label='Pitch');axes[2].set_ylabel('Tilt (deg)');axes[2].legend(frameon=False,fontsize=8)
for ax in axes:
 ax.axvspan(121,123,color='#CC79A7',alpha=.18,lw=0);ax.axvspan(139,145,color='#009E73',alpha=.1,lw=0);ax.set_xlim(39,192)
axes[0].set_title('Flight 44: current and attitude context',loc='left',pad=10);axes[2].set_xlabel('Time from recording start (s)')
fig.subplots_adjust(left=.13,right=.98,bottom=.11,top=.92);save(fig,'flight44_current_attitude')

pd.DataFrame(summaries).to_csv(O/'summary.csv',index=False)
(O/'orientation.json').write_text(json.dumps({'convention':'Looking down, initial drone front is up; behind/observer side is down. Separate origin and initial heading for EACH flight; not a shared geographical overlay.',
 'source':'Same visual convention as yesterday. Current-flight ground ATTITUDE yaw used; yesterday Flight41 heading31.58deg not transferred.',
 'frames':frames,'formula':'right=E*cos(heading)-N*sin(heading); forward=E*sin(heading)+N*cos(heading)',
 'limitations':'GPS-antenna track, not surveyed sensor positions. Geographic heading accuracy and GPS-to-sensor lever arm are unverified. Behind/observer side is schematic, not a measured observer coordinate.'},indent=2))
(O/'assessment.json').write_text(json.dumps({'frozen_model_sha256':modelhash,'no_outlier_rejection':True,
 'selection':'All native samples inside the previously inferred flight envelope; no quiet/current/height/field-flatness screen. Every complete1s scalar bin with >=80% finite GPS is mapped. All native magnetic samples retained in CSV and event time series.',
 'mean_bin_rules':'At least25 native pairs, >=0.9s span, no internal gap>0.1s. Position is median of native interpolated GPS; not independent new GPS fixes.',
 'peak_44':peak.to_dict(),'height_slope_at_peak_m_s':peak_slope,'event_periods':periods.to_dict('records'),
 'interpretation':'44 magnetic peak occurs while descending at about6m and about11m from takeoff. Horizontal movement coincides with excursion; heading and current show no comparably singular change. Nearby-height return has much smaller field. Position-dependent local/cultural field is a plausible explanation, not proven; residual platform/attitude effects remain.',
 'caveats':['Magnetic peak selected for diagnosis only, not calibration/model selection.',
 'All field colours span the entire range of displayed1s means; scales differ by flight. Native spikes are not removed but are averaged in map colours.',
 'GPS reported uncertainty is metre-class; smooth GPS displacement is not surveyed truth.',
 'No flyover object identification or pure vertical-gradient claim.47 is the calibration source.46 hardware unchanged is assumed.']},indent=2))
gallery=''.join(f'<h2>Flight {n}</h2><figure><img src="flight_{n}_gps_topdown.png"><figcaption>Native track in gray; complete1s magnetic averages in colour. Separate takeoff origin and facing direction for this flight. <a href="flight_{n}_gps_3d.png">3D height view</a> · <a href="flight_{n}_1s_gps_field.csv">1s data</a> · <a href="flight_{n}_native_gps_field.csv">All native data</a></figcaption></figure>' for n in [44,45,46,47])
html='''<!doctype html><html lang="en"><meta charset="utf-8"><meta name="viewport" content="width=device-width,initial-scale=1"><title>GPS and Flight44 excursion</title><style>body{font:16px/1.6 Helvetica,Arial,sans-serif;max-width:950px;margin:40px auto;padding:0 20px;color:#222}img{width:100%}figure{margin:25px 0}figcaption{font-size:13px}a{color:#0072b2}</style><body><h1>GPS tracks and Flight44’s magnetic excursion</h1><p>Same frozen38+static residual47 correction. Top means initial front, bottom means behind the drone/your side. Each flight has its own origin and initial logged heading; these separate local views do not place the flights at the same physical site. Coloured dots are1s scalar means. No quiet-window or magnetic outlier screen is applied; native spikes remain in downloadable data and the time series.</p><p>Flight44’s largest1s mean occurs at122.5s, already descending near6.2m. The position is roughly11m from takeoff. The return near5.8m has field about180nT smaller. This is consistent with a position-dependent disturbance, but does not prove geology or rule out remaining aircraft interference. The initial before/after-maximum-height split was not an ascent/descent classification.</p><img src="flight44_field_height_position.png"><p>Pink:121–123s peak. Green:139–145s return at similar height.</p><img src="flight44_current_attitude.png">'''+gallery+'''<p><a href="orientation.json">Orientation definition</a> · <a href="assessment.json">Assessment and limitations</a> · <a href="flight44_event_comparison.csv">Event comparison</a> · <a href="gps_review.zip">All figures/data</a></p><p>GPS is metre-class, not surveyed truth. Coordinates refer to the GPS antenna; boom/sensor lever arm has not been corrected. Height is projected lidar, assuming level ground. Native GPS positions may represent interpolation between fixes. No calibration refit, spatial correction or absolute accuracy claim.</p></body></html>'''
(O/'index.html').write_text(html)
assert modelhash==hashlib.sha256((ROOT/'results/flight47_frozen_models.json').read_bytes()).hexdigest()
with zipfile.ZipFile(O/'gps_review.zip','w',zipfile.ZIP_DEFLATED) as z:
 for p in sorted(O.iterdir()):
  if p.is_file() and p.suffix!='.zip':z.write(p,p.name)
with zipfile.ZipFile(O/'gps_review.zip') as z:assert z.testzip() is None
print(periods.round(2).to_string(index=False));print('44 PEAK',peak.to_dict(),'height slope',peak_slope)
print('FRAMES',frames);print('PASS: rotation direction and distance invariance; frozen model unchanged; native/event outliers retained; ZIP CRC.')
