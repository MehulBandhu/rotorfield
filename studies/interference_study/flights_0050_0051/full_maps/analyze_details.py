"""Peak geometry, calibration sensitivity and all-recording half-second scalar means."""
from pathlib import Path
import hashlib,importlib.util,json
import numpy as np
import pandas as pd
from scipy.spatial import cKDTree

ROOT=Path(__file__).resolve().parent;P=ROOT.parent;O=ROOT/'results';O.mkdir(parents=True,exist_ok=True)
CAL=P.parent/'flights_0048_0049/tl47_only_on48';MODEL=CAL/'results/frozen_47_only_models.json'
m=json.loads(MODEL.read_text());model_hash=hashlib.sha256(MODEL.read_bytes()).hexdigest()
spec=importlib.util.spec_from_file_location('frozen47_helpers',CAL/'fit47.py');helper=importlib.util.module_from_spec(spec);spec.loader.exec_module(helper)
WIDTH=.5
def make_bins(d,n):
    rows=[]
    for k,s in d.groupby(np.floor(d.t/WIDTH).astype(int)):
        x=s.field_nt.to_numpy();t=s.t.to_numpy();N=len(s);X=np.c_[np.ones(N),t-t.mean()]
        residual=x-X@np.linalg.lstsq(X,x,rcond=None)[0]
        half=(s.t>=k*WIDTH+WIDTH/2)
        row=dict(flight=n,bin_start_s=float(k*WIDTH),t=float(s.t.mean()),n=N,duration_s=float(s.t.max()-s.t.min()),
            mean_nt=float(x.mean()),sd_nt=float(x.std(ddof=1)) if N>1 else np.nan,
            detrended_scatter_nt=float(np.sqrt(np.sum(residual**2)/(N-2))) if N>2 else np.nan,
            pressure_m=float(s.pressure_delta_m.median()),lidar_m=float(s.height_m.median()),
            latitude=float(s.latitude.median()),longitude=float(s.longitude.median()),
            right_m=float(s.right_m.median()),forward_m=float(s.forward_m.median()),radius_m=float(s.radius_m.median()),
            hacc_m=float(s.gps_hacc_m.median()),speed_m_s=float(s.gps_speed_m_s.median()),
            powered_fraction=float(s.powered.mean()),gyro_rms_deg_s=float(np.sqrt(np.mean(s.gyro_norm_deg_s**2))),
            current_mean_a=float(s.discharge_a.mean()),current_sd_a=float(s.discharge_a.std()),
            first_quarter_nt=float(s.loc[~half,'field_nt'].mean()),second_quarter_nt=float(s.loc[half,'field_nt'].mean()),
            alternative_mean_nt=float(s.alternative38_TL47_nt.mean()))
        row['fully_powered']=bool(s.powered.all());row['map_ok']=bool(np.isfinite([row['right_m'],row['forward_m'],row['latitude'],row['longitude'],row['mean_nt']]).all())
        row['complete']=bool(N>=16 and row['duration_s']>=.4 and s.t.diff().max()<.1)
        rows.append(row)
    a=pd.DataFrame(rows)
    np.testing.assert_allclose(np.average(a.mean_nt,weights=a.n),d.field_nt.mean(),atol=1e-8)
    assert a.n.sum()==len(d) and not a.bin_start_s.duplicated().any()
    return a
def stats(s,n,label,event_t):
    r=dict(flight=n,label=label,event_t_s=float(event_t),start_s=float(s.t.min()),end_s=float(s.t.max()),n=len(s),
        mean_nt=float(s.field_nt.mean()),sd_nt=float(s.field_nt.std()),pressure_m=float(s.pressure_delta_m.median()),
        pressure_p90_p10_m=float(s.pressure_delta_m.quantile(.9)-s.pressure_delta_m.quantile(.1)),
        lidar_m=float(s.height_m.median()),lidar_valid_fraction=float(s.lidar_valid.mean()),
        radius_m=float(s.radius_m.median()),latitude=float(s.latitude.median()),longitude=float(s.longitude.median()),
        hacc_m=float(s.gps_hacc_m.median()),speed_m_s=float(s.gps_speed_m_s.median()),
        gyro_rms_deg_s=float(np.sqrt(np.mean(s.gyro_norm_deg_s**2))),roll_sd_deg=float(s.roll_deg.std()),
        pitch_sd_deg=float(s.pitch_deg.std()),yaw_sd_deg=float(s.yaw_deg.std()),current_sd_a=float(s.discharge_a.std()))
    return r

DATA={};BINS={};events=[];sens=[];extremes=[];hashes={}
# Source directional support is diagnostic only; it never selects field values.
source=pd.read_csv(m['source_path']);source_v=source[['bx_ut','by_ut','bz_ut']].to_numpy()
source_v=helper.transform(source_v,np.array(m['ellipsoid_parameters']));source_u=source_v/np.linalg.norm(source_v,axis=1)[:,None]
train=helper.runmask(source.t.to_numpy(),m['fit_runs_s']);tree=cKDTree(source_u[train])
for n in [50,51]:
    path=P/f'results/flight_{n}_calibrated_native.csv';hashes[str(path)]=hashlib.sha256(path.read_bytes()).hexdigest();d=pd.read_csv(path)
    raw=d[['bx_ut','by_ut','bz_ut']].to_numpy();v=helper.transform(raw,np.array(m['ellipsoid_parameters']))
    base,X=helper.feature_native(d.t.to_numpy(),v);curves={'47 ellipsoid':base,'47 ellipsoid + static TL':d.field_nt.to_numpy(),
        '38 ellipsoid + TL47':d.alternative38_TL47_nt.to_numpy(),'38 ellipsoid':d.corrected_total_nt.to_numpy()}
    e=m['models']['ellipsoid47_TL16'];curves['47 ellipsoid + full TL']=base-(X[:,:16]-np.array(e['reference_feature_mean']))@np.array(e['coefficients'])
    e=m['models']['ellipsoid47_TL8'];np.testing.assert_allclose(base-(X[:,:8]-np.array(e['reference_feature_mean']))@np.array(e['coefficients']),d.field_nt,atol=1e-8)
    dist=tree.query(v/np.linalg.norm(v,axis=1)[:,None])[0];d['source_nearest_angle_deg']=np.degrees(2*np.arcsin(np.clip(dist/2,0,1)))
    for name,y in curves.items():
        d['method_'+name]=y
        z=(y-d.field_nt.to_numpy())[d.powered]
        sens.append(dict(flight=n,method=name,median_difference_nt=float(np.median(z)),p95_abs_difference_nt=float(np.percentile(abs(z),95)),
            sd_of_method_difference_nt=float(z.std(ddof=1)),powered_sd_nt=float(y[d.powered].std(ddof=1))))
    a=make_bins(d,n);a.to_csv(O/f'flight{n}_all_recorded_0p5s.csv',index=False);DATA[n]=d;BINS[n]=a
    valid=d.powered&d.pressure_delta_m.notna()&d.radius_m.notna()
    for label,col in [('Maximum pressure altitude','pressure_delta_m'),('Maximum horizontal radius','radius_m')]:
        idx=d.loc[valid,col].idxmax();r=d.loc[idx];tp=float(r.t);window=d[d.powered&d.t.between(tp-1,tp+1,inclusive='left')]
        event=stats(window,n,label,tp);event.update(instant_field_nt=float(r.field_nt),instant_pressure_m=float(r.pressure_delta_m),
            instant_radius_m=float(r.radius_m),instant_lidar_m=float(r.height_m) if np.isfinite(r.height_m) else None)
        events.append(event)
        for name,y in curves.items():
            mask=window.index
            extremes.append(dict(flight=n,label=label,method=name,mean_nt=float(y[mask].mean()),sd_nt=float(y[mask].std(ddof=1))))

# Find every major low-height excursion by geometry, then select the largest reported radius.
d=DATA[50];a=BINS[50];eligible=a.fully_powered&a.pressure_m.between(.5,15)&a.map_ok
inside=eligible&a.radius_m.gt(12);groups=[];current=[]
for i,r in a.iterrows():
    if inside.iloc[i] and (not current or r.t-a.loc[current[-1],'t']<.8):current.append(i)
    else:
        if current:groups.append(current);current=[]
        if inside.iloc[i]:current=[i]
if current:groups.append(current)
runs=[]
for group in groups:
    chunk=a.loc[group]
    if chunk.radius_m.max()<15:continue
    peak=chunk.loc[chunk.radius_m.idxmax()];tp=float(peak.t)
    before=a[(a.t<tp)&eligible&(a.radius_m<=8)];after=a[(a.t>tp)&eligible&(a.radius_m<=8)]
    assert len(before) and len(after)
    lo=float(before.t.iloc[-1]-2);hi=float(after.t.iloc[0]+2)
    s=d[d.powered&d.t.between(lo,hi,inclusive='both')];imax=s.radius_m.idxmax();r=d.loc[imax];tp=float(r.t)
    w=s[s.t.between(tp-1,tp+1,inclusive='left')]
    row=stats(w,50,'Major horizontal excursion',tp);row.update(run_start_s=lo,run_end_s=hi,max_radius_m=float(r.radius_m),peak_pressure_m=float(r.pressure_delta_m))
    runs.append(row)
runs=pd.DataFrame(runs).drop_duplicates('event_t_s').sort_values('event_t_s').reset_index(drop=True);runs.insert(0,'run_id',np.arange(1,len(runs)+1))
assert len(runs)>=1;chosen=runs.loc[runs.max_radius_m.idxmax()]
far=a[a.fully_powered&a.t.between(chosen.run_start_s,chosen.run_end_s)].copy();far['direction']=np.where(far.t<=chosen.event_t_s,'Outward','Return')
far.to_csv(O/'flight50_farthest_run_0p5s.csv',index=False);runs.to_csv(O/'flight50_major_excursions.csv',index=False)

pd.DataFrame(events).to_csv(O/'extreme_windows.csv',index=False);pd.DataFrame(extremes).to_csv(O/'extreme_calibration_comparison.csv',index=False)
pd.DataFrame(sens).to_csv(O/'calibration_sensitivity.csv',index=False)
coverage=[]
for n,d in DATA.items():
    a=BINS[n];flight=a[a.fully_powered]
    coverage.append(dict(flight=n,native_pairs=len(d),bins=len(a),mapped_bins=int(a.map_ok.sum()),fully_powered_bins=len(flight),
        powered_mapped_bins=int((flight.map_ok).sum()),half_second_sd_median_nt=float(flight.sd_nt.median()),
        detrended_scatter_median_nt=float(flight.detrended_scatter_nt.median()),
        source_angle_median_deg=float(d.loc[d.powered,'source_nearest_angle_deg'].median()),
        source_within5deg_fraction=float((d.loc[d.powered,'source_nearest_angle_deg']<=5).mean())))
pd.DataFrame(coverage).to_csv(O/'coverage_and_scatter.csv',index=False)
payload={}
for n,a in BINS.items():
    # All mapped record bins retained; phase and height filtering are display-only.
    keys=['t','right_m','forward_m','pressure_m','mean_nt','sd_nt','detrended_scatter_nt','latitude','longitude','hacc_m','radius_m','fully_powered','n']
    rows=[]
    for r in a[a.map_ok].to_dict('records'):
        rows.append([round(float(r[k]),7 if k in ['latitude','longitude'] else 3) if isinstance(r[k],(int,float,np.number)) and not isinstance(r[k],bool) and np.isfinite(r[k]) else bool(r[k]) if k=='fully_powered' else None for k in keys])
    payload[str(n)]={'keys':keys,'points':rows}
(O/'map_data.json').write_text(json.dumps(payload,separators=(',',':'),allow_nan=False))
method={'averaging_seconds':WIDTH,'model_sha256':model_hash,'fit_on_new_data':False,
    'coverage':'All recorded native magnetometer pairs enter half-second bins; positions missing GPS remain inCSV and cannot be mapped. Ground bins are retained; maps can switch scope.',
    'error_definition':'Within-bin sample SD is variability, not absolute field error. Detrended scatter removes a linear time trend inside each half-second bin and is only short-term residual scatter, not full uncertainty or a correction.',
    '3D':'Altitude mode uses pressure-altitude change; field mode raises measured track points by their total field. No inferred continuous magnetic surface or surveyed building geometry.',
    'farthest_run':chosen.to_dict(),'extreme_window':'Fixed2s centred on each telemetry-defined peak; no magnetic selection. Individual instant values are exported but averaged windows are reported.',
    'ground_and_height':'No reseting pressure/GPS origin after50landing. Heights vary; 2Dcollapses height. Ground/motors-off samples available as a separate display scope.',
    'calibration':'Compare previously frozen47ellipsoid/staticTL/fullTL and38+47 methods. Similar outputs cannot establish independent absolute correctness.',
    'source_hashes':hashes}
(ROOT/'METHOD.json').write_text(json.dumps(method,indent=2))
assert hashlib.sha256(MODEL.read_bytes()).hexdigest()==model_hash
assert all(hashlib.sha256(Path(p).read_bytes()).hexdigest()==h for p,h in hashes.items())
print('EXTREMES',pd.DataFrame(events)[['flight','label','event_t_s','instant_pressure_m','instant_radius_m','mean_nt','sd_nt','pressure_p90_p10_m','lidar_valid_fraction','gyro_rms_deg_s','current_sd_a']].round(3).to_string(index=False))
print('RUNS',runs[['run_id','run_start_s','run_end_s','event_t_s','max_radius_m','peak_pressure_m','mean_nt','sd_nt']].round(3).to_string(index=False))
print('SENSITIVITY',pd.DataFrame(sens).round(3).to_string(index=False));print('SCATTER',pd.DataFrame(coverage).round(3).to_string(index=False))
print('PASS: every raw paired sample binned, frozen model parity, peak selection by telemetry, original files unchanged.')
