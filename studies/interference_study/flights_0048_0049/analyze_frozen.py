"""Independent terrace-flight checks with frozen TL47; scalar-first averaging throughout."""
from pathlib import Path
import os
from datetime import datetime,timezone
import ast,hashlib,json,struct,zipfile
import numpy as np
import pandas as pd
from scipy import signal
from scipy.spatial import cKDTree
from pyproj import Geod,Transformer
import ppigrf
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.ticker import AutoMinorLocator,MaxNLocator,ScalarFormatter

ROOT=Path(__file__).resolve().parent;O=ROOT/'results';F=ROOT/'figures';PREV=ROOT.parent/'flights_0044_0047'
modelpath=PREV/'results/flight47_frozen_models.json';modelhash=hashlib.sha256(modelpath.read_bytes()).hexdigest()
models=json.loads(modelpath.read_text());e=models['residual_TL_static47'];beta=np.array(e['coefficients']);ref=np.array(e['reference_feature_mean'])
package=json.loads((PREV/'results/calibration_package.json').read_text());cal=package['baseline_38'];offset=np.array(cal['offset_ut']);L=np.array(cal['matrix'])
np.testing.assert_allclose(beta,package['selected_residual_47']['coefficients'])
assert modelhash==json.loads((PREV/'results/flight47_calibration_assessment.json').read_text())['frozen_model_sha256']
boot=np.load(PREV/'results/flight47_selected_bootstrap.npz');draws=boot['coefficients'];blocks=boot['block_seconds']
assert draws.shape==(160,8)
def take(path,names):
 tree=ast.parse(path.read_text());exec(compile(ast.Module(body=[n for n in tree.body if isinstance(n,ast.FunctionDef) and n.name in names],type_ignores=[]),str(path),'exec'),globals())
take(PREV/'plot_height_averages.py',['aggregate'])
take(PREV/'audit_confidence.py',['read_point_dbf'])
def apply(d):
 v=d[['bx_ut','by_ut','bz_ut']].to_numpy();vc=(v-offset)@L.T;u=vc/np.linalg.norm(vc,axis=1)[:,None];x,y,z=u.T
 X=np.c_[u,40*(x*x-z*z),40*(y*y-z*z),80*x*y,80*x*z,80*y*z]
 y38=np.linalg.norm(vc,axis=1)*1000;tl=y38-(X-ref)@beta
 return y38,tl,X,u
def envelope(values):
 limits=[np.percentile(values[blocks==b],[2.5,97.5]) for b in [6,12]]
 return float(min(a[0] for a in limits)),float(max(a[1] for a in limits))

# Use exactly the original source fitting directions, rather than fitting to either new flight.
src=pd.read_csv(PREV/'results/flight_47_native.csv');src=src[src[['bx_ut','by_ut','bz_ut','discharge_a']].notna().all(axis=1)]
t40=np.arange(np.ceil(src.t.iloc[0]*40),np.floor(src.t.iloc[-1]*40))/40
vv=np.column_stack([np.interp(t40,src.t,src[k]) for k in ['bx_ut','by_ut','bz_ut']]);vv=signal.sosfiltfilt(signal.butter(6,8,fs=40,output='sos'),vv,axis=0)[::2]
tt=t40[::2];vv=(vv-offset)@L.T;uu=vv/np.linalg.norm(vv,axis=1)[:,None];train=np.zeros(len(tt),bool)
for lo,hi in json.loads((PREV/'results/flight47_calibration_assessment.json').read_text())['fit_runs_s']:train|=(tt>=lo-1e-8)&(tt<hi-1e-8)
assert train.sum()==1468;tree=cKDTree(uu[train])
limits={'gyro_rms_deg_s':20,'roll_sd_deg':2.5,'pitch_sd_deg':2.5,'yaw_sd_deg':3,'current_sd_a':.8,'height_p90_p10_m':.2,'gps_speed_m_s':.35}
protocol={'source_flight':47,'new_independent_checks':[48,49],'frozen_model_sha256':modelhash,
 'calibration':'Flight38 static ellipsoid + eight static residual TL47 terms, applied per native disjoint SET/RESET pair; no new fit or mean alignment.',
 'averaging':'Non-overlapping1s/5s scalar field bins; original paired bandwidth retained before scalar averaging. Never vector smoothing before field norm.',
 'hover_screen':{'window_s':2,'minimum_native_pairs':65,'minimum_height_m':.5,'minimum_range_valid_fraction':.9,'armed_required':True,'discharge_min_a':12,**limits},
 'selection':'Highest qualifying relaxed window. If none above15m, select the above15m complete window minimizing maximum threshold-normalized telemetry ratio, explicitly screen failed. Magnetic values do not enter selection.',
 'strict_hover':'Original strict motion/current/height screen AND complete powered telemetry and medianGPSspeed<=0.35m/s.',
 'height':'Projected lidar clearance to viewed surface, usually terrace. GLOBAL_POSITION_INT relative_alt is a fused flight-controller estimate, not raw barometric altitude; it is shown separately with a preflight zero. No inferred building-height offset.',
 'uncertainty':'Within-window SD descriptive;160 moving-block source coefficient draws conditional on fixed38 baseline/model/ridge/gauge. Not total error or absolute calibration confidence.',
 'survey':'Point distances reported explicitly; compare provisional droneF−IGRF14 with survey observed_m−attached_igrf. No survey values used to choose coefficients or windows.'}
(ROOT/'PROTOCOL.json').write_text(json.dumps(protocol,indent=2))
survey_dir=Path(os.environ.get('NGDR_SURVEY_DIR', ROOT.parent/'input'/'ngdr')).expanduser()
survey_files=sorted(survey_dir.rglob('*.dbf'))
if not survey_files: raise FileNotFoundError('Set NGDR_SURVEY_DIR to the extracted ground survey directory.')
SURVEY=pd.DataFrame([row for p in survey_files for row in read_point_dbf(p)]).drop_duplicates('gid')
geod=Geod(ellps='WGS84');DATA={};WINDOWS=[];SELECTED=[];BANDS=[];SUMMARIES=[];surveyrows=[]

plt.rcParams.update({'font.family':'sans-serif','font.sans-serif':['Helvetica','Arial','DejaVu Sans'],'font.size':9,'axes.labelsize':10,'axes.titlesize':10,
 'axes.linewidth':.8,'xtick.direction':'in','ytick.direction':'in','xtick.top':True,'ytick.right':True,'svg.fonttype':'none'})
COL={48:'#0072B2',49:'#D55E00'}
def save(fig,stem):
 for ext in ['png','svg']:fig.savefig(F/f'{stem}.{ext}',dpi=210)
 plt.close(fig)
def axes(ax):
 ax.xaxis.set_minor_locator(AutoMinorLocator());ax.yaxis.set_minor_locator(AutoMinorLocator());ax.ticklabel_format(axis='y',style='plain',useOffset=False)

for n in [48,49]:
 d=pd.read_csv(O/f'flight_{n}_native.csv');raw=pd.read_csv(ROOT/f'input/flight_{n:04d}/mmc5983.csv')
 assert np.all(np.diff(raw.seq)==1) and np.all(raw.pol.to_numpy()[1:]*raw.pol.to_numpy()[:-1]==-1)
 assert raw[['x','y','z']].ge(0).all().all() and raw[['x','y','z']].lt(2**18).all().all()
 signed=raw.pol.to_numpy()[:,None]*(raw[['x','y','z']].to_numpy()-131072)*6.103515625/1000;used=(len(raw)//2)*2
 np.testing.assert_allclose(signed[:used].reshape(-1,2,3).mean(axis=1),d[['bx_ut','by_ut','bz_ut']],atol=1e-12)
 y38,y,X,u=apply(d);np.testing.assert_allclose(y38,d.corrected_total_nt,atol=1e-7)
 d['field38_nt']=y38;d['field_tl47_nt']=y;d['native_corrected_total_nt']=y
 w=np.array(models['ellipsoid47']['parameters']);P=np.array([[np.exp(w[3]),w[5],w[6]],[0,np.exp(w[4]),w[7]],[0,0,np.exp(-w[3]-w[4])]])
 d['field_ellipsoid47_nt']=np.linalg.norm((d[['bx_ut','by_ut','bz_ut']].to_numpy()-w[:3])@P.T,axis=1)*1000
 distance=tree.query(u)[0];d['source47_direction_distance_deg']=np.degrees(2*np.arcsin(np.clip(distance/2,0,1)))
 summary=json.loads((O/f'flight_{n}_summary.json').read_text());lo,hi=summary['airborne_span_s'];inspan=d[d.t.between(lo,hi,inclusive='left')].copy()
 a=aggregate(inspan,1);five=aggregate(inspan,5)
 for seconds,binned in [(1,a),(5,five)]:
  valid=binned[binned.complete]
  keep=inspan[(np.floor(inspan.t/seconds)*seconds).isin(valid.start_s)]
  np.testing.assert_allclose(np.average(valid.mean_nt,weights=valid.n),keep.field_tl47_nt.mean(),atol=1e-8)
 a.to_csv(O/f'flight_{n}_1s.csv',index=False);five.to_csv(O/f'flight_{n}_5s.csv',index=False)
 d.to_csv(O/f'flight_{n}_calibrated_native.csv',index=False)
 q=pd.read_csv(O/f'flight_{n}_quiet_selection.csv');rows=[]
 for r in q.itertuples():
  mask=d.t.between(r.start_s,r.end_s,inclusive='left');s=d[mask]
  required=['height_m','roll','pitch','yaw','discharge_a','armed','gyro_norm_deg_s','gps_speed_m_s','latitude','longitude']
  complete=(len(s)>=65 and s[required].notna().all().all() and (s.armed==1).all() and (s.discharge_a>12).all() and s.in_flight_span.all() and r.range_valid_fraction>=.9 and r.height_m>=.5)
  if not complete:continue
  failed=[k for k,v in limits.items() if getattr(r,k)>v]
  values=y[mask];design=X[mask]-ref;conditional=y38[mask].mean()-design.mean(axis=0)@draws.T;cl,ch=envelope(conditional)
  rows.append(dict(flight=n,start_s=r.start_s,end_s=r.end_s,height_m=float(s.height_m.median()),height_p90_p10_m=r.height_p90_p10_m,
   mean_nt=float(values.mean()),sd_nt=float(values.std(ddof=1)),n=len(values),field38_mean_nt=float(s.field38_nt.mean()),
   ellipsoid47_mean_nt=float(s.field_ellipsoid47_nt.mean()),passes_relaxed=len(failed)==0,passes_strict_hover=bool(r.accepted and r.gps_speed_m_s<=.35),
   failed='; '.join(failed),threshold_ratio=max(getattr(r,k)/v for k,v in limits.items()),
   latitude=float(s.latitude.median()),longitude=float(s.longitude.median()),gps_hacc_m=float(s.gps_hacc_m.median()),gps_speed_m_s=r.gps_speed_m_s,
   gyro_rms_deg_s=r.gyro_rms_deg_s,roll_sd_deg=r.roll_sd_deg,pitch_sd_deg=r.pitch_sd_deg,yaw_sd_deg=r.yaw_sd_deg,current_sd_a=r.current_sd_a,
   current_mean_a=float(s.discharge_a.mean()),conditional_cal_low_nt=cl,conditional_cal_high_nt=ch,
   source47_within5deg_fraction=float((s.source47_direction_distance_deg<=5).mean())))
 windows=pd.DataFrame(rows);assert len(windows)>0;WINDOWS.append(windows);windows.to_csv(O/f'flight_{n}_window_checks.csv',index=False)
 highgood=windows[(windows.height_m>=15)&windows.passes_relaxed]
 chosen=(highgood.sort_values('height_m',ascending=False).iloc[0] if len(highgood) else windows[windows.height_m>=15].sort_values('threshold_ratio').iloc[0]).to_dict()
 chosen['selection']='Highest qualifying relaxed window' if len(highgood) else 'Closest high candidate; screen failed'
 mask=d.t.between(chosen['start_s'],chosen['end_s'],inclusive='left');s=d[mask]
 gps=pd.read_csv(ROOT/f'input/flight_{n:04d}/mav/GPS_RAW_INT.csv').drop_duplicates('time_usec')
 gps=gps[(gps.fix_type>=3)&(gps.alt_ellipsoid!=0)&gps.t_mono.between(s.t_mono.min(),s.t_mono.max())];assert len(gps)>=5
 sys=pd.read_csv(ROOT/f'input/flight_{n:04d}/mav/SYSTEM_TIME.csv');sys=sys[sys.time_unix_usec>1e15]
 mid=float(s.t_mono.median());assert sys.t_mono.min()<mid<sys.t_mono.max()
 date=datetime.fromtimestamp(float(np.interp(mid,sys.t_mono,sys.time_unix_usec/1e6)),timezone.utc).replace(tzinfo=None)
 ell=float(gps.alt_ellipsoid.median()/1e6);igrf=float(np.linalg.norm([v.item() for v in ppigrf.igrf(chosen['longitude'],chosen['latitude'],ell,date)]))
 chosen.update(utc=date.isoformat()+'Z',gps_ellipsoid_m=ell*1000,igrf14_nt=igrf,F_minus_igrf_nt=chosen['mean_nt']-igrf)
 _,_,dist=geod.inv(np.full(len(SURVEY),chosen['longitude']),np.full(len(SURVEY),chosen['latitude']),SURVEY.geometry_lon.to_numpy(),SURVEY.geometry_lat.to_numpy())
 nearest=SURVEY.copy();nearest['distance_m']=dist;nearest=nearest.nsmallest(5,'distance_m');nearest['flight']=n;nearest['drone_F_minus_igrf_nt']=chosen['F_minus_igrf_nt'];nearest['drone_minus_survey_anomaly_nt']=chosen['F_minus_igrf_nt']-nearest.magnetic_a;surveyrows.append(nearest)
 chosen.update(nearest_survey_anomaly_nt=float(nearest.magnetic_a.iloc[0]),nearest_survey_distance_m=float(nearest.distance_m.iloc[0]))
 SELECTED.append(chosen)
 aa=a[a.complete&a.height_m.ge(.5)].copy();aa['band']=pd.cut(aa.height_m,[.5,3,6,10,15,20,25,30,35],right=False)
 bands=aa.groupby('band',observed=True).agg(mean_height_m=('height_m','median'),mean_nt=('mean_nt','mean'),sd_of_1s_means_nt=('mean_nt','std'),seconds=('n','size')).reset_index();bands['flight']=n;BANDS.append(bands)
 # Keep clearance and the fused FC altitude distinct, using a fixed preflight zero only.
 base=d[(d.t<lo)&(d.armed==0)].baro_relative_m.median();base=base if np.isfinite(base) else 0
 delta=d.loc[d.in_flight_span & d.height_m.ge(.5),'height_m']-(d.loc[d.in_flight_span & d.height_m.ge(.5),'baro_relative_m']-base)
 peak=d.loc[d.height_m.idxmax()]
 SUMMARIES.append(dict(flight=n,flight_span_s=hi-lo,max_lidar_clearance_m=float(peak.height_m),max_lidar_time_s=float(peak.t),
  strict_hover_windows=int(windows.passes_strict_hover.sum()),relaxed_hover_windows=int(windows.passes_relaxed.sum()),
  high_relaxed_windows=int(len(highgood)),median_reported_gps_hacc_m=float(inspan.gps_hacc_m.median()),
  clock_fit_p90_ms=summary['clock']['robust_fit_residual_p90_ms'],closure_complete=summary['complete'],
  lidar_minus_launch_baro_median_m=float(delta.median()),lidar_minus_launch_baro_p10_m=float(delta.quantile(.1)),lidar_minus_launch_baro_p90_m=float(delta.quantile(.9))))
 DATA[n]=(d,a,five,windows,X,y38)

 fig,(ax,ah)=plt.subplots(2,1,sharex=True,figsize=(8,5),gridspec_kw={'height_ratios':[2,1],'hspace':.08})
 ax.plot(inspan.t,inspan.field_tl47_nt,c='#cccccc',lw=.35,label='Native calibrated readings')
 ax.plot(a.t,a.mean_nt,c=COL[n],lw=.8,label='1 s scalar mean');ax.plot(five.t,five.mean_nt,c='#222222',lw=1.15,label='5 s scalar mean')
 ax.set_title(f'Flight {n}: frozen TL47 correction and terrace clearance',loc='left',pad=10);ax.set_ylabel('Corrected total field (nT)');ax.legend(frameon=False,fontsize=7.5,loc='best')
 ah.plot(d.t,d.height_m,c=COL[n],lw=.8,label='Projected lidar clearance');ah.plot(d.t,d.baro_relative_m-base,c='#999999',ls='--',lw=.6,label='Flight-controller relative altitude')
 ah.set_ylabel('Clearance (m)');ah.set_xlabel('Time from recording start (s)');ah.set_ylim(bottom=0);ah.legend(frameon=False,fontsize=7.5,loc='best')
 for axis in [ax,ah]:axis.set_xlim(lo,hi);axes(axis);axis.axvspan(chosen['start_s'],chosen['end_s'],color=COL[n],alpha=.12,lw=0)
 fig.subplots_adjust(left=.12,right=.98,bottom=.12,top=.92);save(fig,f'flight_{n}_field_and_clearance')

 fig,ax=plt.subplots(figsize=(6.6,3.4));ax.plot(s.t,s.field_tl47_nt,'o-',c=COL[n],ms=2.3,lw=.65);ax.axhline(chosen['mean_nt'],c='#222222',ls='--',lw=.7)
 ax.axhspan(chosen['mean_nt']-chosen['sd_nt'],chosen['mean_nt']+chosen['sd_nt'],color=COL[n],alpha=.08,lw=0)
 ax.set_title(f'Flight {n}: {chosen["start_s"]:.0f}–{chosen["end_s"]:.0f} s, {chosen["height_m"]:.2f} m'+(' (screen failed)' if not chosen['passes_relaxed'] else ''),loc='left',pad=10)
 ax.set_xlabel('Time from recording start (s)');ax.set_ylabel('Corrected total field (nT)');axes(ax);ax.set_xlim(chosen['start_s'],chosen['end_s']);fig.tight_layout(pad=1);save(fig,f'flight_{n}_high_window')

selected=pd.DataFrame(SELECTED);selected.to_csv(O/'selected_high_windows.csv',index=False)
pd.concat(WINDOWS,ignore_index=True).to_csv(O/'all_window_checks.csv',index=False)
pd.concat(BANDS,ignore_index=True).to_csv(O/'height_bands_tl47.csv',index=False)
pd.concat(surveyrows,ignore_index=True).to_csv(O/'nearest_survey_points.csv',index=False)
pd.DataFrame(SUMMARIES).to_csv(O/'summary.csv',index=False)

# A single, unambiguous height plot: all scalar bins; no before/after-peak grouping.
fig,ax=plt.subplots(figsize=(7.4,4.1))
for n in [48,49]:
 d,a,_,w,_,_=DATA[n];a=a[a.complete&a.height_m.ge(.5)];b=next(x for x in BANDS if x.flight.iloc[0]==n)
 ax.scatter(a.height_m,a.mean_nt,c=COL[n],s=12,alpha=.35,label=f'Flight {n}: 1 s means')
 ax.plot(b.mean_height_m,b.mean_nt,'o-',c=COL[n],lw=1,ms=3)
 good=w[w.passes_relaxed];ax.scatter(good.height_m,good.mean_nt,marker='s',facecolors='none',edgecolors=COL[n],lw=1.2,s=65,zorder=5)
ax.set_title('Terrace flights: corrected field versus lidar clearance',loc='left',pad=10);ax.set_xlabel('Projected clearance above surface below (m)');ax.set_ylabel('Corrected total field (nT)');ax.set_xlim(0,30)
axes(ax);ax.legend(frameon=False,fontsize=8,loc='best');fig.tight_layout(pad=1);save(fig,'field_vs_clearance')

# Compare selected higher windows with the same fixed correction on historical43; no pooling.
previous43=pd.read_csv(ROOT.parent/'flights_0041_0043/results/flight_43_native.csv');c43=previous43[previous43.t.between(72,74,inclusive='left')];y43,f43,_,_=apply(c43)
historical=dict(flight=43,start_s=72,end_s=74,height_m=float(c43.height_m.median()),mean_nt=float(f43.mean()),sd_nt=float(f43.std(ddof=1)),field38_mean_nt=float(y43.mean()),latitude=float(c43.latitude.median()),longitude=float(c43.longitude.median()))
(O/'historical43_same_calibration.json').write_text(json.dumps(historical,indent=2))

# Paired source-bootstrap change, accounting for shared coefficient errors; remains non-colocated.
r48,r49=SELECTED;pair={}
for a,b in [(48,49)]:
 rows=[]
 for n,r in [(48,r48),(49,r49)]:
  d,_,_,_,X,y38=DATA[n];mask=d.t.between(r['start_s'],r['end_s'],inclusive='left');rows.append(y38[mask].mean()-(X[mask]-ref).mean(axis=0)@draws.T)
 change=rows[1]-rows[0];low,high=envelope(change)
 _,_,dist=geod.inv(r48['longitude'],r48['latitude'],r49['longitude'],r49['latitude'])
 pair=dict(first=48,second=49,height_difference_m=r49['height_m']-r48['height_m'],reported_horizontal_separation_m=dist,
  field_difference_nt=r49['mean_nt']-r48['mean_nt'],conditional_change_low_nt=low,conditional_change_high_nt=high,both_pass_relaxed=bool(r48['passes_relaxed'] and r49['passes_relaxed']),
  interpretation='Separate flights and positions, with source-shared coefficient sensitivity only. Flight 48 window fails the hover screen; this is not a qualified matched repeat or proof of a pure vertical gradient.')
(O/'high_window_comparison.json').write_text(json.dumps(pair,indent=2))

# Shared GPS frame: initial Flight48 front up, preserving actual offsets between flights.
d0=DATA[48][0];start=json.loads((O/'flight_48_summary.json').read_text())['airborne_span_s'][0];ground=d0[d0.t.between(start-8,start-3,inclusive='left')].dropna(subset=['latitude','longitude','yaw'])
lat0,lon0=ground[['latitude','longitude']].median();psi=float(np.angle(np.exp(1j*ground.yaw).mean()));tr=Transformer.from_crs('EPSG:4326',f'+proj=tmerc +lat_0={lat0} +lon_0={lon0} +k=1 +datum=WGS84 +units=m',always_xy=True)
fig,ax=plt.subplots(figsize=(6.6,5))
for n in [48,49]:
 d,a,_,_,_,_=DATA[n];lo,hi=json.loads((O/f'flight_{n}_summary.json').read_text())['airborne_span_s'];z=d[d.t.between(lo,hi,inclusive='left')]
 E,N=tr.transform(z.longitude.to_numpy(),z.latitude.to_numpy());right=E*np.cos(psi)-N*np.sin(psi);forward=E*np.sin(psi)+N*np.cos(psi)
 ax.plot(right,forward,c=COL[n],lw=.65,alpha=.55,label=f'Flight {n}')
 r=next(r for r in SELECTED if r['flight']==n);E,N=tr.transform(r['longitude'],r['latitude']);rx,ry=E*np.cos(psi)-N*np.sin(psi),E*np.sin(psi)+N*np.cos(psi)
 ax.scatter(rx,ry,c=COL[n],s=55,marker='o' if r['passes_relaxed'] else 'x',zorder=5)
 ax.add_patch(plt.Circle((rx,ry),r['gps_hacc_m'],fill=False,ls='--',lw=.7,color=COL[n],alpha=.65))
 ax.annotate(f'{n}: {r["height_m"]:.1f} m',(rx,ry),xytext=(6,12 if n==48 else -18),textcoords='offset points',fontsize=8,color=COL[n])
ax.scatter(0,0,c='#222222',marker='^',s=40);ax.set_aspect('equal',adjustable='datalim');ax.margins(.15);ax.set_title('GPS tracks: initial Flight 48 front is up',loc='left',pad=10)
ax.set_xlabel('Right from Flight 48 takeoff (m)');ax.set_ylabel('Forward from Flight 48 takeoff (m)');ax.legend(frameon=False);axes(ax);fig.tight_layout(pad=1);save(fig,'gps_shared_frame')

verdict={'frozen_model_sha256':modelhash,'fit_performed_on48_or49':False,'source47_fit_fixed':True,
 'raw_checks':'Original sequence, SET/RESET alternation,18-bit ADC bounds, disjoint-pair reconstruction verified for both flights.',
 'source_confirmation':json.loads((ROOT/'user_context.json').read_text()),'summaries':SUMMARIES,'selected_windows':SELECTED,'high_window_comparison':pair,
 'caveats':['Both logger metadata closures are incomplete; unrecorded tails unknown, available continuity verified.',
 'No strict quiet hover passes.49has one relaxed high window;48has no passing high window. Failed candidates remain labelled.',
 'Terrace clearance is not street-level AGL or surveyed magnetometer altitude. Lidar/flight-controller altitude agreement is a consistency check, not a truth reference. The legacy baro_relative_m column is fused GLOBAL_POSITION_INT.relative_alt, not raw pressure-derived altitude.',
 'Absolute field and building-clean clearance are unverified. Baseline38was calibrated near terrace; source47required relaxed height-stability gating.',
 'GPS uncertainty and lever-arm offset prevent exact co-location claims. Building footprint and lidar return surface not independently surveyed.',
 'Conditional parameter bootstrap fixes the static38calibration, model, ridge and reference gauge; not total accuracy.',
 'Ground survey point comparisons have different heights/epochs and sparse sampling; no extrapolation or field alignment applied.']}
(O/'assessment.json').write_text(json.dumps(verdict,indent=2))
assert modelhash==hashlib.sha256(modelpath.read_bytes()).hexdigest()
print('SUMMARY',pd.DataFrame(SUMMARIES).round(3).to_string(index=False),flush=True)
print('HIGH WINDOWS',selected.round(3).to_string(index=False),flush=True)
print('PAIR',json.dumps(pair),flush=True);print('43 SAME MODEL',historical,flush=True)
print('PASS:frozen source models, native scalar-first values, disjoint raw reconstruction, unchanged gates, no new-flight fitting.',flush=True)
