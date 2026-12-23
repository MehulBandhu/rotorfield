"""Compare seven terrace recordings with one frozen, native-scalar-first correction."""
from pathlib import Path
import ast, hashlib, importlib.util, json, zipfile
import numpy as np
import pandas as pd
from scipy import signal
from scipy.spatial import cKDTree
from pyproj import Geod
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.ticker import AutoMinorLocator

ROOT=Path(__file__).resolve().parent;STUDY=ROOT.parents[1];O=ROOT/'results';F=ROOT/'figures'
for folder in [O,F,ROOT/'input']:folder.mkdir(exist_ok=True)
previous=STUDY/'flights_0044_0047';package_path=previous/'results/calibration_package.json'
package=json.loads(package_path.read_text());base=package['baseline_38'];offset=np.array(base['offset_ut']);L=np.array(base['matrix'])
entry=package['selected_residual_47'];beta=np.array(entry['coefficients']);ref=np.array(entry['reference_feature_mean'])
def apply(d):
    v=(d[['bx_ut','by_ut','bz_ut']].to_numpy()-offset)@L.T
    norm=np.linalg.norm(v,axis=1);u=v/norm[:,None];x,y,z=u.T
    X=np.c_[u,40*(x*x-z*z),40*(y*y-z*z),80*x*y,80*x*z,80*y*z]
    return norm*1000,norm*1000-(X-ref)@beta,u
def aggregate(d):
    rows=[]
    for k,s in d.groupby(np.floor(d.t).astype(int)):
        if len(s)<25 or s.t.max()-s.t.min()<.9 or s.t.diff().max()>.1:continue
        rows.append(dict(flight=int(s.flight.iloc[0]),start_s=int(k),t=k+.5,n=len(s),height_m=float(s.height_m.median()),
            mean_nt=float(s.tl47_nt.mean()),sd_nt=float(s.tl47_nt.std()),field38_mean_nt=float(s.field38_nt.mean())))
    return pd.DataFrame(rows)

# Flight39 lacked the newer common telemetry schema; reconstruct it from its unchanged raw logs.
link=ROOT/'input/flight_0039';source=STUDY/'calibration_0038/input/flight_0039'
if not link.exists():link.symlink_to(source,target_is_directory=True)
assert link.resolve()==source
if not (O/'flight_39_native.csv').exists():
    spec=importlib.util.spec_from_file_location('raw_history',STUDY/'flights_0041_0043/analyze.py')
    raw=importlib.util.module_from_spec(spec);spec.loader.exec_module(raw);raw.ROOT=ROOT
    raw.CONFIRMATION='Historical unchanged hardware confirmation; common reconstruction only, no new calibration.'
    raw.summarize(39)

paths={37:STUDY/'airborne_tl_study/results/flight_37_native.csv',39:O/'flight_39_native.csv',
    **{n:STUDY/f'flights_0041_0043/results/flight_{n}_native.csv' for n in [41,42,43]},
    **{n:ROOT.parent/f'results/flight_{n}_native.csv' for n in [48,49]}}
hashes={str(p):hashlib.sha256(p.read_bytes()).hexdigest() for p in [package_path,*paths.values()]}

# Only a coverage diagnostic: original Flight47 fitting directions; no coefficient fit.
src=pd.read_csv(previous/'results/flight_47_native.csv').dropna(subset=['bx_ut','by_ut','bz_ut','discharge_a'])
t40=np.arange(np.ceil(src.t.iloc[0]*40),np.floor(src.t.iloc[-1]*40))/40
vv=np.column_stack([np.interp(t40,src.t,src[k]) for k in ['bx_ut','by_ut','bz_ut']])
vv=signal.sosfiltfilt(signal.butter(6,8,fs=40,output='sos'),vv,axis=0)[::2]
vc=(vv-offset)@L.T;uu=vc/np.linalg.norm(vc,axis=1)[:,None];tt=t40[::2];train=np.zeros(len(tt),bool)
for lo,hi in json.loads((previous/'results/flight47_calibration_assessment.json').read_text())['fit_runs_s']:
    train|=(tt>=lo-1e-8)&(tt<hi-1e-8)
assert train.sum()==1468;tree=cKDTree(uu[train])

limits={'gyro_rms_deg_s':20,'roll_sd_deg':2.5,'pitch_sd_deg':2.5,'yaw_sd_deg':3,'current_sd_a':.8,'height_p90_p10_m':.2,'gps_speed_m_s':.35}
ALL=[];QUIET=[];SUMMARY=[];DATA={};HIGH=[]
for n,p in paths.items():
    d=pd.read_csv(p);q=pd.read_csv(p.parent/f'flight_{n}_quiet_selection.csv')
    y38,y,u=apply(d);np.testing.assert_allclose(y38,d.corrected_total_nt,atol=1e-7)
    d['flight']=n;d['field38_nt']=y38;d['tl47_nt']=y
    near=tree.query(u)[0];d['source_distance_deg']=np.degrees(2*np.arcsin(np.clip(near/2,0,1)))
    if n in [48,49]:
        saved=pd.read_csv(p.parent/f'flight_{n}_calibrated_native.csv')
        np.testing.assert_allclose(y,saved.field_tl47_nt,atol=1e-8)
    powered=d.in_flight_span & (d.armed==1) & (d.discharge_a>12) & d.height_m.ge(.5)
    a=aggregate(d[powered]);assert len(a)>0
    keep=d[powered & np.floor(d.t).isin(a.start_s)]
    np.testing.assert_allclose(np.average(a.mean_nt,weights=a.n),keep.tl47_nt.mean(),atol=1e-8)
    ALL.append(a);DATA[n]=(d,a)
    checks=[]
    for r in q.itertuples():
        s=d[d.t.between(r.start_s,r.end_s,inclusive='left')]
        required=['height_m','roll','pitch','yaw','discharge_a','armed','gyro_norm_deg_s','gps_speed_m_s','latitude','longitude']
        complete=(len(s)>=65 and s[required].notna().all().all() and (s.armed==1).all() and (s.discharge_a>12).all()
            and s.in_flight_span.all() and r.range_valid_fraction>=.9 and r.height_m>=.5)
        if not complete:continue
        failed=[k for k,v in limits.items() if getattr(r,k)>v]
        checks.append(dict(flight=n,start_s=r.start_s,end_s=r.end_s,height_m=float(s.height_m.median()),n=len(s),
            mean_nt=float(s.tl47_nt.mean()),sd_nt=float(s.tl47_nt.std()),field38_mean_nt=float(s.field38_nt.mean()),
            passes_relaxed=not failed,passes_strict_hover=bool(r.accepted and r.gps_speed_m_s<=.35),failed='; '.join(failed),
            latitude=float(s.latitude.median()),longitude=float(s.longitude.median()),gps_hacc_m=float(s.gps_hacc_m.median()),
            gps_speed_m_s=r.gps_speed_m_s,source47_nearest_direction_median_deg=float(s.source_distance_deg.median()),
            source47_within5deg_fraction=float((s.source_distance_deg<=5).mean())))
    w=pd.DataFrame(checks);QUIET.append(w);good=w[w.passes_relaxed]
    assert len(good)>0  # Each recording has at least one relaxed window, not necessarily at its peak.
    high=good.sort_values(['height_m','start_s'],ascending=[False,True]).iloc[0].to_dict();HIGH.append(high)
    SUMMARY.append(dict(flight=n,max_projected_clearance_m=float(d.loc[d.in_flight_span,'height_m'].max()),
        scalar_1s_bins=len(a),strict_hover_windows=int(w.passes_strict_hover.sum()),relaxed_hover_windows=len(good),
        selected_start_s=high['start_s'],selected_end_s=high['end_s'],selected_height_m=high['height_m'],
        selected_mean_nt=high['mean_nt'],selected_sd_nt=high['sd_nt'],source47_nearest_direction_median_deg=high['source47_nearest_direction_median_deg']))

allbins=pd.concat(ALL,ignore_index=True);windows=pd.concat(QUIET,ignore_index=True);high=pd.DataFrame(HIGH);summary=pd.DataFrame(SUMMARY)
allbins.to_csv(O/'all_flights_1s.csv',index=False);windows.to_csv(O/'all_window_checks_tl47.csv',index=False)
high.to_csv(O/'highest_relaxed_windows_tl47.csv',index=False);summary.to_csv(O/'comparison_summary.csv',index=False)
bands=[]
for lo,hi in [(3.25,3.75),(5.75,6.25)]:
    z=allbins[allbins.height_m.between(lo,hi,inclusive='left')]
    for n,s in z.groupby('flight'):
        bands.append(dict(flight=n,height_band_low_m=lo,height_band_high_m=hi,seconds=len(s),
            mean_height_m=float(s.height_m.mean()),mean_nt=float(s.mean_nt.mean()),
            qualification='Descriptive moving bins; not quiet-only or GPS-matched.'))
pd.DataFrame(bands).to_csv(O/'common_height_bands.csv',index=False)

plt.rcParams.update({'font.family':'sans-serif','font.sans-serif':['Helvetica','Arial','DejaVu Sans'],'font.size':9,
    'axes.labelsize':10,'axes.titlesize':10,'axes.linewidth':.8,'xtick.direction':'in','ytick.direction':'in','xtick.top':True,'ytick.right':True,'svg.fonttype':'none'})
col={37:'#009E73',39:'#AA4499',41:'#777777',42:'#B58B00',43:'#56B4E9',48:'#0072B2',49:'#D55E00'}
def finish(fig,ax,name):
    ax.set_xlabel('Projected clearance above terrace (m)');ax.set_ylabel('Calibrated total field (nT)')
    ax.ticklabel_format(axis='y',style='plain',useOffset=False);ax.xaxis.set_minor_locator(AutoMinorLocator());ax.yaxis.set_minor_locator(AutoMinorLocator())
    ax.legend(frameon=False,fontsize=8,ncol=2);fig.tight_layout(pad=1)
    for ext in ['png','svg']:fig.savefig(F/f'{name}.{ext}',dpi=220)
    plt.close(fig)
for zoom,name,title in [(False,'all_flights_field_height','Terrace flights: one frozen calibration'),(True,'low_height_comparison','Common lower-height range: 0.5–7 m')]:
    fig,ax=plt.subplots(figsize=(8,4.5))
    for n in paths:
        a=DATA[n][1];a=a[a.height_m<=7] if zoom else a
        ax.scatter(a.height_m,a.mean_nt,s=13 if n<48 else 18,c=col[n],alpha=.55 if n<48 else .75,
            marker='o' if n<48 else ('^' if n==48 else 's'),label=f'Flight {n}',linewidths=0)
    ax.set_title(title,loc='left',pad=10);ax.set_xlim(.4,7 if zoom else 30)
    finish(fig,ax,name)

fig,ax=plt.subplots(figsize=(8,4.2))
for n in paths:
    a=DATA[n][1];a=a[a.height_m.between(2,7)]
    if not len(a):continue
    ax.scatter(a.height_m,a.mean_nt,s=15 if n<48 else 22,c=col[n],alpha=.6 if n<48 else .8,
        marker='o' if n<48 else ('^' if n==48 else 's'),label=f'Flight {n}',linewidths=0)
ax.set_title('Field detail at 2–7 m clearance',loc='left',pad=10);ax.set_xlim(2,7);ax.set_ylim(40700,41300)
finish(fig,ax,'overlap_detail')

fig,ax=plt.subplots(figsize=(8,4.3))
for n in paths:
    z=windows[(windows.flight==n)&windows.passes_relaxed]
    ax.errorbar(z.height_m,z.mean_nt,yerr=z.sd_nt,fmt='o',c=col[n],ms=3.5,capsize=2,lw=.6,alpha=.75,label=f'Flight {n}')
    h=high[high.flight==n].iloc[0]
    ax.annotate(str(n),(h.height_m,h.mean_nt),xytext=(5,8 if n not in [41,48] else -14),textcoords='offset points',fontsize=8,color=col[n])
ax.set_xlim(.4,30);ax.set_title('Relaxed-screen hover windows: mean ± sample SD',loc='left',pad=10)
finish(fig,ax,'quiet_windows_field_height')

# Same nominal height is not the same point: export GPS separation for the selected windows.
geod=Geod(ellps='WGS84');pairs=[]
for i,r in high.iterrows():
    for _,s in high.iloc[i+1:].iterrows():
        _,_,dist=geod.inv(r.longitude,r.latitude,s.longitude,s.latitude)
        pairs.append(dict(first=int(r.flight),second=int(s.flight),height_difference_m=s.height_m-r.height_m,
            reported_horizontal_separation_m=dist,field_difference_nt=s.mean_nt-r.mean_nt,
            GPS_coincidence_verified=False))
pd.DataFrame(pairs).to_csv(O/'selected_window_pair_geometry.csv',index=False)
manifest={'flights':list(paths),'calibration':'Frozen Flight38 ellipsoid + eight static residual TL47 terms; no fit, offset alignment or height correction.',
    'source_flight':47,'processing':'Native disjoint pairs -> per-vector calibration and scalar TL -> disjoint 1 s scalar means. Same reconstruction, pair count and telemetry checks for39.',
    'gates':{'window_s':2,'minimum_pairs':65,'range_valid_fraction':.9,'minimum_height_m':.5,'armed':1,'minimum_discharge_a':12,**limits},
    'selection':'Highest passing relaxed window per flight, selected without magnetic values. No requirement that it coincide with the flight peak. All complete eligible windows exported.',
    'height':'Projected lidar, same definition for every flight. Different sensor positions, roof features and boom lever arm remain unresolved.',
    'limitations':['No spatial co-registration or time-varying field correction. Flights are not pooled or averaged together.',
        'Window SD describes native sample scatter, not field accuracy or a confidence interval.',
        'No old flight reached today\'s 24–29 m height range. Low-flight profiles cannot validate those higher readings.',
        'Source-direction proximity is a diagnostic only; original source47 filtering is used solely to reconstruct its fitting-direction cloud.',
        'All methods share provisional Flight38 baseline. Applying one calibration permits a fair comparison but does not prove transfer accuracy.'],
    'source_sha256':hashes}
assert all(hashlib.sha256(Path(p).read_bytes()).hexdigest()==h for p,h in hashes.items())
(ROOT/'METHOD.json').write_text(json.dumps(manifest,indent=2))

display=summary[['flight','max_projected_clearance_m','selected_start_s','selected_end_s','selected_height_m','selected_mean_nt','selected_sd_nt','strict_hover_windows']].copy()
display.columns=['Flight','Maximum clearance (m)','Window start (s)','End (s)','Window clearance (m)','Mean (nT)','Sample SD (nT)','Strict hover windows']
parts=['''<!doctype html><html lang="en"><meta charset="utf-8"><meta name="viewport" content="width=device-width,initial-scale=1"><title>Terrace flight comparison</title>
<style>body{font:16px/1.6 Helvetica,Arial,sans-serif;max-width:1000px;margin:45px auto;padding:0 24px;color:#222}h1{font-size:27px}h2{font-size:21px}table{border-collapse:collapse;font-size:13px;display:block;overflow:auto}td,th{padding:7px 9px;border-bottom:1px solid #ccc;text-align:right}figure{margin:35px 0;max-width:900px}img{width:100%}figcaption{font-size:13px;color:#444}a{color:#0072b2}</style><body>
<h1>Flights 37, 39, 41–43 and 48–49</h1><p>3 December 2026. One fixed Flight38 ellipsoid + eight-term static residual TL47 applied to every native disjoint pair. No new fit, mean shift or height-based magnetic correction.</p>
<p>Earlier flights sample only roughly 1–6 m of terrace clearance, versus 24–29 m today. Height, horizontal position, heading, power, date and calibration-transfer error can all contribute to differences. The comparison retains those differences instead of aligning field levels.</p>''',
display.to_html(index=False,border=0,float_format=lambda x:f'{x:,.2f}'),
'<p>Table: highest passing relaxed 2 s window per flight, not necessarily the peak altitude. Same unchanged gates for all seven. Flight48’s passing window is low at 138–140 s; its previously shown high 106–108 s window still fails yaw and GPS speed. Flight39 has one relaxed 8–10 s interval, while no original strict window passes.</p>']
captions={'all_flights_field_height':'All complete powered 1 s scalar means above 0.5 m, including moving portions. No magnetic outlier rejection, interpolation in height or across-flight alignment. Different markers identify the two new flights.',
    'low_height_comparison':'The same points restricted to the shared lower-height region. Field39 and some transitions are visibly dispersed. A shared height does not establish a shared magnetic-sensor location.',
    'overlap_detail':'Visual zoom only: 2–7 m and 40,700–41,300 nT. All points outside this display remain in the full-range figures and CSV. Flight39 has no data at these heights. Around 6 m, the new profiles sit above Flight43; positions, times and motion also differ.',
    'quiet_windows_field_height':'All passing relaxed-screen 2 s windows; bars are ±1 native sample SD. Labels identify each flight’s highest passing interval. Tight scatter does not establish absolute accuracy. Flight48’s 24 m interval is absent because it fails the hover screen.'}
for stem,caption in captions.items():
    parts.append(f'<figure><a href="figures/{stem}.svg"><img src="figures/{stem}.png" alt="{stem}"></a><figcaption>{caption}</figcaption></figure>')
parts+=['<h2>What agrees, and what remains uncertain</h2><p>Highest relaxed windows in Flights37,41 and42 are at 3.36–3.50 m and give 40,834.9–40,884.3 nT, a 49.4 nT spread. Flight43 gives 40,941.6 nT at 6.03 m. These are broadly compatible with an increase away from the terrace, but the different GPS positions and receiver uncertainty prevent an exact repeat claim.</p>',
'<p>There is imperfect overlap even within a shared height band: at 5.75–6.25 m, Flight43 averages 40,933.6 nT (six 1 s bins), Flight48 41,042.6 nT (four bins), and Flight49 41,033.0 nT (one bin). These descriptive moving samples differ by about 100 nT and are not matched in GPS position or qualified as quiet hovers. Height alone cannot account for every difference. <a href="results/common_height_bands.csv">Common height-band values</a>.</p>',
'<p>Flight39 is an exception: 41,669.5 nT at only 0.78 m. Its GPS position is several metres away from the other selected intervals, and orientation/model sensitivity and the roof field remain possible contributors. It cannot serve as an independent high-altitude baseline. The data do not justify treating height alone as a universal correction.</p>',
'<p>Flight49 gives 41,685.4 nT at 28.76 m, about 744 nT above the selected Flight43 interval. This is a cross-flight difference, not a demonstrated pure vertical gradient. No earlier requested flight provides a same-position high-altitude control. Absolute field accuracy remains unverified.</p>',
'<p><a href="results/comparison_summary.csv">Summary CSV</a> · <a href="results/highest_relaxed_windows_tl47.csv">Selected windows, GPS and source-direction diagnostic</a> · <a href="results/all_window_checks_tl47.csv">All eligible window checks</a> · <a href="results/all_flights_1s.csv">All plotted scalar means</a> · <a href="results/selected_window_pair_geometry.csv">Selected-window GPS separations</a> · <a href="METHOD.json">Method and source hashes</a> · <a href="review_bundle.zip">Review bundle</a></p></body></html>']
(ROOT/'index.html').write_text('\n'.join(parts))
with zipfile.ZipFile(ROOT/'review_bundle.zip','w',zipfile.ZIP_DEFLATED) as z:
    for p in [ROOT/'index.html',ROOT/'METHOD.json',ROOT/'compare.py',*O.glob('*tl47.csv'),O/'comparison_summary.csv',O/'common_height_bands.csv',O/'all_flights_1s.csv',O/'selected_window_pair_geometry.csv',*F.glob('*field_height.*'),*F.glob('low_height_comparison.*'),*F.glob('overlap_detail.*')]:
        z.write(p,p.relative_to(ROOT))
    z.write(package_path,'frozen_calibration_package.json')
with zipfile.ZipFile(ROOT/'review_bundle.zip') as z:assert z.testzip() is None
print(summary.round(3).to_string(index=False))
print('PASS: same frozen native calibration, preserved scalar means, unchanged source files and common hover gates.')
