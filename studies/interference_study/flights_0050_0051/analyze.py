"""Frozen calibration, pressure height, geometry and telemetry-selected measurements."""
from pathlib import Path
from datetime import datetime,timezone
import hashlib,json
import numpy as np
import pandas as pd
from pyproj import Transformer,Geod

ROOT=Path(__file__).resolve().parent;O=ROOT/'results';PREV=ROOT.parent/'flights_0048_0049'
MODEL=PREV/'tl47_only_on48/results/frozen_47_only_models.json'
M=json.loads(MODEL.read_text());W=np.array(M['ellipsoid_parameters']);ENTRY=M['models']['ellipsoid47_TL8']
MODEL_HASH=hashlib.sha256(MODEL.read_bytes()).hexdigest()
assert ENTRY['terms']==8 and M['source_flight']==47
OLD=json.loads((ROOT.parent/'flights_0044_0047/results/calibration_package.json').read_text())
GEOD=Geod(ellps='WGS84')
LIMITS={'gyro_rms_deg_s':20,'roll_sd_deg':2.5,'pitch_sd_deg':2.5,'yaw_sd_deg':3,'current_sd_a':.8,'height_p90_p10_m':.2}
def features(v):
    norm=np.linalg.norm(v,axis=1);u=v/norm[:,None];x,y,z=u.T
    return norm*1000,np.c_[u,40*(x*x-z*z),40*(y*y-z*z),80*x*y,80*x*z,80*y*z]
def calibrated(d):
    raw=d[['bx_ut','by_ut','bz_ut']].to_numpy();mat=np.array(M['ellipsoid_matrix'])
    y,X=features((raw-W[:3])@mat.T)
    primary=y-(X-np.array(ENTRY['reference_feature_mean']))@np.array(ENTRY['coefficients'])
    c=OLD['baseline_38'];e=OLD['selected_residual_47']
    y,X=features((raw-np.array(c['offset_ut']))@np.array(c['matrix']).T)
    secondary=y-(X-np.array(e['reference_feature_mean']))@np.array(e['coefficients'])
    return primary,secondary
def interp(x,y,t,max_gap):
    z=pd.DataFrame({'x':x,'y':y}).dropna().sort_values('x').drop_duplicates('x');x=z.x.to_numpy();y=z.y.to_numpy()
    assert len(x)>1
    out=np.interp(t,x,y,left=np.nan,right=np.nan);i=np.searchsorted(x,t,side='right')
    ok=(i>0)&(i<len(x));gap=np.full(len(t),np.inf);gap[ok]=x[i[ok]]-x[i[ok]-1]
    out[gap>max_gap]=np.nan
    return out
def packet_time(d,clock,origin):
    if 'time_boot_ms' in d:ft=d.time_boot_ms.to_numpy()/1000
    elif 'time_usec' in d and d.time_usec.max()<1e12:ft=d.time_usec.to_numpy()/1e6
    else:return d.t_mono.to_numpy()-origin
    return ft+clock['offset_pi_minus_fc_s']+clock['relative_clock_slope_ppm']*1e-6*(ft-clock['reference_fc_s'])-origin
def pressure_alt(p):return 145366.45*.3048*(1-(np.asarray(p)/1013.25)**.190284)
def load(n):
    folder=ROOT if n in [50,51] else PREV
    d=pd.read_csv(folder/f'results/flight_{n}_native.csv');s=json.loads((folder/f'results/flight_{n}_summary.json').read_text())
    origin=float((d.t_mono-d.t).median());np.testing.assert_allclose(d.t_mono-d.t,origin,atol=1e-9)
    d['field_nt'],d['alternative38_TL47_nt']=calibrated(d)
    if n==48:
        saved=pd.read_csv(PREV/'tl47_only_on48/results/flight48_all_methods_native.csv')
        np.testing.assert_allclose(d.field_nt,saved.ellipsoid47_TL8,atol=1e-8)
    lo,hi=s['airborne_span_s']
    ground=d[d.t.between(lo-20,lo-5,inclusive='left')&(d.armed==0)&(d.discharge_a<2)]
    assert len(ground)>100 and ground.t.diff().max()<.1
    p=pd.read_csv(folder/f'input/flight_{n:04d}/mav/SCALED_PRESSURE.csv')
    p=p[(p.src_sys==1)&(p.src_comp==1)].sort_values('time_boot_ms').drop_duplicates('time_boot_ms')
    p['t']=packet_time(p,s['clock'],origin);assert p.press_abs.between(500,1100).all()
    ref=p[p.t.between(ground.t.min(),ground.t.max())];assert len(ref)>100
    p0=float(ref.press_abs.median());p['pressure_delta_m']=pressure_alt(p.press_abs)-pressure_alt(p0)
    assert abs(float(p.loc[ref.index,'pressure_delta_m'].median()))<.02
    d['pressure_delta_m']=interp(p.t,p.pressure_delta_m,d.t.to_numpy(),.2)
    d['fc_relative_delta_m']=d.baro_relative_m-float(ground.baro_relative_m.median())
    lat0,lon0=ground[['latitude','longitude']].median();assert np.isfinite([lat0,lon0]).all()
    heading=float(np.angle(np.exp(1j*ground.yaw.dropna()).mean()))
    tr=Transformer.from_crs('EPSG:4326',f'+proj=tmerc +lat_0={lat0} +lon_0={lon0} +k=1 +datum=WGS84 +units=m',always_xy=True)
    east,north=tr.transform(d.longitude.to_numpy(),d.latitude.to_numpy())
    d['east_takeoff_m']=east;d['north_takeoff_m']=north
    d['right_m']=east*np.cos(heading)-north*np.sin(heading);d['forward_m']=east*np.sin(heading)+north*np.cos(heading)
    d['radius_m']=np.hypot(east,north)
    sys=pd.read_csv(folder/f'input/flight_{n:04d}/mav/SYSTEM_TIME.csv');sys=sys[sys.time_unix_usec>1e15]
    d['utc_unix_s']=interp(sys.t_mono,sys.time_unix_usec/1e6,d.t_mono.to_numpy(),.5)
    gps=pd.read_csv(folder/f'input/flight_{n:04d}/mav/GPS_RAW_INT.csv').drop_duplicates('time_usec')
    gps=gps[(gps.fix_type>=3)&(gps.h_acc>0)].copy();gps['t']=packet_time(gps,s['clock'],origin)
    gps['longitude']=gps.lon/1e7;gps['latitude']=gps.lat/1e7
    gps['east'],gps['north']=tr.transform(gps.longitude.to_numpy(),gps.latitude.to_numpy())
    d['powered']=(d.in_flight_span)&(d.armed==1)&(d.discharge_a>12)
    q=pd.read_csv(folder/f'results/flight_{n}_quiet_selection.csv')
    info=dict(flight=n,origin_latitude=float(lat0),origin_longitude=float(lon0),takeoff_heading_deg=float(np.degrees(heading)),
        origin_reported_hacc_m=float(ground.gps_hacc_m.median()),pressure_reference_hpa=p0,reference_start_s=float(ref.t.min()),reference_end_s=float(ref.t.max()),
        max_pressure_delta_m=float(p.pressure_delta_m.max()),max_projected_lidar_m=float(d.height_m.max()),max_reported_horizontal_radius_m=float(d.loc[d.powered,'radius_m'].max()),
        flight_span_s=[lo,hi],clock_p90_ms=s['clock']['robust_fit_residual_p90_ms'],complete=s['complete'],
        median_powered_gps_hacc_m=float(d.loc[d.powered,'gps_hacc_m'].median()),model_delta_median_nt=float((d.field_nt-d.alternative38_TL47_nt)[d.powered].median()))
    if n in [50,51]:
        raw=pd.read_csv(folder/f'input/flight_{n:04d}/mmc5983.csv')
        assert np.all(np.diff(raw.seq)==1) and np.all(raw.pol.to_numpy()[1:]*raw.pol.to_numpy()[:-1]==-1)
        assert raw[['x','y','z']].ge(0).all().all() and raw[['x','y','z']].lt(2**18).all().all()
        signed=raw.pol.to_numpy()[:,None]*(raw[['x','y','z']].to_numpy()-131072)*6.103515625/1000
        np.testing.assert_allclose(signed[:len(raw)//2*2].reshape(-1,2,3).mean(axis=1),d[['bx_ut','by_ut','bz_ut']],atol=1e-12)
    return d,p,q,gps,info
def scalar_bins(d,n):
    rows=[]
    for k,s in d[d.powered].groupby(np.floor(d.loc[d.powered,'t']).astype(int)):
        if len(s)<25 or s.t.max()-s.t.min()<.9 or s.t.diff().max()>.1:continue
        finite=lambda c:float(s[c].notna().mean())
        gy=float(np.sqrt(np.mean(s.gyro_norm_deg_s**2)))
        row=dict(flight=n,start_s=int(k),t=k+.5,n=len(s),mean_nt=float(s.field_nt.mean()),sd_nt=float(s.field_nt.std()),
            alternative_mean_nt=float(s.alternative38_TL47_nt.mean()),pressure_m=float(s.pressure_delta_m.median()) if finite('pressure_delta_m')>=.9 else np.nan,
            lidar_m=float(s.height_m.median()) if finite('height_m')>=.8 else np.nan,
            latitude=float(s.latitude.median()),longitude=float(s.longitude.median()),radius_m=float(s.radius_m.median()),
            right_m=float(s.right_m.median()),forward_m=float(s.forward_m.median()),east_m=float(s.east_takeoff_m.median()),north_m=float(s.north_takeoff_m.median()),
            speed_m_s=float(s.gps_speed_m_s.median()),hacc_m=float(s.gps_hacc_m.median()),gyro_rms_deg_s=gy,
            roll_sd_deg=float(s.roll_deg.std()),pitch_sd_deg=float(s.pitch_deg.std()),yaw_sd_deg=float(s.yaw_deg.std()),current_sd_a=float(s.discharge_a.std()))
        motion_complete=s[['roll','pitch','yaw','gyro_norm_deg_s','discharge_a']].notna().all().all()
        row['profile_ok']=bool(motion_complete and finite('pressure_delta_m')>=.9 and finite('latitude')>=.9 and finite('longitude')>=.9 and finite('gps_speed_m_s')>=.9
            and row['hacc_m']<=3 and row['speed_m_s']<=.5 and gy<=20 and max(row['roll_sd_deg'],row['pitch_sd_deg'])<=2.5 and row['yaw_sd_deg']<=3 and row['current_sd_a']<=.8)
        row['motion_ok_without_speed']=bool(motion_complete and finite('latitude')>=.9 and finite('longitude')>=.9 and row['hacc_m']<=3
            and gy<=20 and max(row['roll_sd_deg'],row['pitch_sd_deg'])<=2.5 and row['yaw_sd_deg']<=3 and row['current_sd_a']<=.8)
        row['position_group']='near launch (≤5 m)' if row['radius_m']<=5 else 'farther from launch (>5 m)'
        rows.append(row)
    a=pd.DataFrame(rows);keep=d[d.powered&np.floor(d.t).isin(a.start_s)]
    np.testing.assert_allclose(np.average(a.mean_nt,weights=a.n),keep.field_nt.mean(),atol=1e-8)
    return a
def windows(d,q,gps,n):
    rows=[]
    for r in q.itertuples():
        s=d[d.t.between(r.start_s,r.end_s,inclusive='left')]
        required=['height_m','pressure_delta_m','roll','pitch','yaw','discharge_a','armed','gyro_norm_deg_s','gps_speed_m_s','latitude','longitude']
        if len(s)<65 or not s[required].notna().all().all() or not s.powered.all() or r.range_valid_fraction<.9 or r.height_m<.5:continue
        g=gps[gps.t.between(r.start_s,r.end_s,inclusive='left')];xy=g[['east','north']].to_numpy()
        diameter=float(np.linalg.norm(xy[:,None,:]-xy[None,:,:],axis=2).max()) if len(g) else np.inf
        center=np.median(xy,axis=0) if len(g) else np.array([np.nan,np.nan]);p90=float(np.quantile(np.linalg.norm(xy-center,axis=1),.9)) if len(g) else np.inf
        failed=[k for k,v in LIMITS.items() if getattr(r,k)>v]
        mapping_ok=len(g)>=5 and s.gps_hacc_m.median()<=3
        relaxed=not failed and r.gps_speed_m_s<=.35
        strict=bool(r.accepted and r.gps_speed_m_s<=.35)
        steady=not failed and .35<r.gps_speed_m_s<=3 and diameter<=4 and p90<=2.5
        tier='strict hover' if strict else 'relaxed hover' if relaxed else 'steady moving path average' if steady else 'rejected'
        if not mapping_ok:tier='rejected'
        utc=float(s.utc_unix_s.median());row=dict(flight=n,start_s=r.start_s,end_s=r.end_s,n=len(s),mean_nt=float(s.field_nt.mean()),sd_nt=float(s.field_nt.std()),
            alternative_mean_nt=float(s.alternative38_TL47_nt.mean()),pressure_m=float(s.pressure_delta_m.median()),lidar_m=float(s.height_m.median()),
            latitude=float(s.latitude.median()),longitude=float(s.longitude.median()),right_m=float(s.right_m.median()),forward_m=float(s.forward_m.median()),
            radius_m=float(s.radius_m.median()),hacc_m=float(s.gps_hacc_m.median()),speed_m_s=r.gps_speed_m_s,
            gps_fixes=len(g),gps_path_diameter_m=diameter,gps_radius_p90_m=p90,passes_relaxed_hover=relaxed,
            passes_strict_hover=strict,map_tier=tier,failed='; '.join(failed),utc=datetime.fromtimestamp(utc,timezone.utc).isoformat() if np.isfinite(utc) else None)
        row.update({k:getattr(r,k) for k in LIMITS})
        first=s[s.t<r.start_s+1].field_nt;second=s[s.t>=r.start_s+1].field_nt
        row.update(first_second_mean_nt=float(first.mean()),second_second_mean_nt=float(second.mean()),
            change_between_1s_halves_nt=float(second.mean()-first.mean()),min_nt=float(s.field_nt.min()),max_nt=float(s.field_nt.max()),
            lag1_correlation=float(np.corrcoef(s.field_nt.to_numpy()[:-1],s.field_nt.to_numpy()[1:])[0,1]))
        rows.append(row)
    return pd.DataFrame(rows)

def main():
    data={};bins=[];allwindows=[];infos=[];bands=[]
    for n in [48,49,50,51]:
        d,p,q,gps,info=load(n);a=scalar_bins(d,n);w=windows(d,q,gps,n)
        a.to_csv(O/f'flight_{n}_scalar_1s.csv',index=False);w.to_csv(O/f'flight_{n}_window_checks.csv',index=False)
        if n in [50,51]:d.to_csv(O/f'flight_{n}_calibrated_native.csv',index=False);p.to_csv(O/f'flight_{n}_pressure_native.csv',index=False)
        info.update(strict_hover_windows=int(w.passes_strict_hover.sum()),relaxed_hover_windows=int(w.passes_relaxed_hover.sum()),mapping_windows=int(w.map_tier.ne('rejected').sum()),
            profile_1s_bins=int(a.profile_ok.sum()),all_1s_bins=len(a))
        bins.append(a);allwindows.append(w);infos.append(info);data[n]=(d,p,w,a)
        prof=a[a.profile_ok & a.pressure_m.ge(.5)].copy();prof['band']=pd.cut(prof.pressure_m,[.5,2,5,10,15,20,25,30,35,40,50],right=False)
        for (group,band),s in prof.groupby(['position_group','band'],observed=True):
            bands.append(dict(flight=n,position_group=group,height_band=str(band),seconds=len(s),pressure_m=float(s.pressure_m.median()),
                mean_nt=float(s.mean_nt.mean()),sd_of_1s_means_nt=float(s.mean_nt.std()),median_hacc_m=float(s.hacc_m.median())))
    pd.DataFrame(infos).to_csv(O/'summary.csv',index=False);pd.concat(bins,ignore_index=True).to_csv(O/'all_scalar_1s.csv',index=False)
    pd.DataFrame(bands).to_csv(O/'profile_height_bands.csv',index=False)
    pd.concat(allwindows,ignore_index=True).to_csv(O/'all_window_checks.csv',index=False)
    a50=data[50][3];exc=a50[a50.pressure_m.between(.5,15)&(a50.radius_m>=5)&(a50.hacc_m<=3)].copy()
    assert len(exc)>0;exc['pressure_band_low_m']=np.floor(exc.pressure_m)
    band=float(exc.groupby('pressure_band_low_m').size().sort_values(ascending=False).index[0]);detail=exc[exc.pressure_band_low_m==band].copy()
    exc.to_csv(O/'flight50_horizontal_excursion_all.csv',index=False);detail.to_csv(O/'flight50_horizontal_height_stratum.csv',index=False)
    groups=[]
    for k,s in detail.groupby((np.floor(detail.radius_m/2)*2).astype(int)):
        if len(s)<3:continue
        groups.append(dict(radius_bin_start_m=int(k),seconds=len(s),radius_m=float(s.radius_m.median()),pressure_m=float(s.pressure_m.median()),mean_nt=float(s.mean_nt.mean()),sd_of_1s_means_nt=float(s.mean_nt.std()),alternative_mean_nt=float(s.alternative_mean_nt.mean())))
    pd.DataFrame(groups).to_csv(O/'flight50_horizontal_radius_bins.csv',index=False)
    # Geometry-only one-to-one cross-date pairing: no field-based match selection.
    paired=[];p50=a50[a50.profile_ok&a50.pressure_m.ge(.5)].reset_index(drop=True)
    for n in [48,49]:
        ref=data[n][3];ref=ref[ref.profile_ok&ref.pressure_m.ge(.5)].reset_index(drop=True)
        if not len(ref):continue
        A,B=np.meshgrid(np.arange(len(p50)),np.arange(len(ref)),indexing='ij');A=A.ravel();B=B.ravel()
        dh=np.abs(p50.pressure_m.to_numpy()[A]-ref.pressure_m.to_numpy()[B])
        _,_,dist=GEOD.inv(p50.longitude.to_numpy()[A],p50.latitude.to_numpy()[A],ref.longitude.to_numpy()[B],ref.latitude.to_numpy()[B])
        valid=(dh<=.5)&(dist<=3);ids=np.flatnonzero(valid);score=(dh/.5)**2+(dist/3)**2;useda=set();usedb=set()
        for k in ids[np.argsort(score[ids])]:
            i,j=int(A[k]),int(B[k])
            if i in useda or j in usedb:continue
            useda.add(i);usedb.add(j);r,s=p50.iloc[i],ref.iloc[j]
            paired.append(dict(reference=n,time50_s=r.t,time_reference_s=s.t,pressure50_m=r.pressure_m,pressure_reference_m=s.pressure_m,
                separation_m=float(dist[k]),height_difference_m=float(dh[k]),field50_nt=r.mean_nt,field_reference_nt=s.mean_nt,
                difference50_minus_reference_nt=r.mean_nt-s.mean_nt,hacc50_m=r.hacc_m,hacc_reference_m=s.hacc_m,
                note='Reported GPS/pressure geometry only; not certified co-location or independent repeat.'))
    pd.DataFrame(paired).to_csv(O/'geometry_matched_profile_pairs.csv',index=False)
    map51=data[51][2];map51=map51[map51.map_tier.ne('rejected')].sort_values('start_s').copy();map51.insert(0,'point_id',[f'P{i+1}' for i in range(len(map51))])
    map51.to_csv(O/'flight51_screened_gps_values.csv',index=False)
    feats=[]
    for r in map51.to_dict('records'):
        props={k:v for k,v in r.items() if k not in ['latitude','longitude']}
        props['interpretation']='Motion-screened 2s average with strong within-window variation; not validated stationary point truth.'
        feats.append(dict(type='Feature',geometry=dict(type='Point',coordinates=[r['longitude'],r['latitude']]),properties=props))
    (O/'flight51_screened_values.geojson').write_text(json.dumps(dict(type='FeatureCollection',features=feats,calibration_sha256=MODEL_HASH,
        coordinate_note='WGS84 GPS-antenna coordinates; magnetometer lever arm uncorrected. Heights and moving path footprints vary.'),indent=2,allow_nan=False))
    context=json.loads((ROOT/'user_context.json').read_text());context['flight50_landing']='User confirmed landing and takeoff at the258–283s low-current pause.';(ROOT/'user_context.json').write_text(json.dumps(context,indent=2))
    assessment={'model_sha256':MODEL_HASH,'model_fit_on50_or51':False,'method':'47-only ellipsoid + static TL;48/49 recalculated identically.',
        'infos':infos,'horizontal_detail_pressure_band_m':[band,band+1],'horizontal_detail_seconds':len(detail),'horizontal_total_seconds':len(exc),
        'flight51_map_windows':len(map51),'flight51_hover_windows':int(map51.map_tier.isin(['strict hover','relaxed hover']).sum()),
        'flight51_moving_windows':int(map51.map_tier.eq('steady moving path average').sum()),
        'flight51_stationarity':'All motion-screened51observations show large first-versus-second-second changes. These are descriptive averages, not established stable magnetic point values. Magnetic flatness was not used to select them.',
        'caveats':['Lidar ceiling35m and changed surface under the roof-edge excursion prevent treating range as a universal launch-height measure.',
            'Pressure altitude has standard-atmosphere scale error, weather drift and flow effects; no surveyed height datum or drift removal.',
            '2s moving observations average over an extended GPS path and are not quiet point truth; heights differ between51points.',
            'Absolute field, GPS truth and magnetometer lever arm unverified. Within-window SD is not absolute error.',
            'No reference magnetometer or cross-date temporal field correction. New datasets have incomplete recording closures; available raw pairs checked.']}
    (O/'assessment.json').write_text(json.dumps(assessment,indent=2))
    assert hashlib.sha256(MODEL.read_bytes()).hexdigest()==MODEL_HASH
    print(pd.DataFrame(infos).round(3).to_string(index=False),flush=True)
    print('51MAPPED',map51[['point_id','start_s','end_s','mean_nt','sd_nt','pressure_m','lidar_m','latitude','longitude','map_tier','gps_path_diameter_m']].round(4).to_string(index=False),flush=True)
    print('50HORIZONTAL',band,band+1,len(detail),pd.DataFrame(groups).round(3).to_string(index=False),flush=True)
    if paired:print('PAIRED',pd.DataFrame(paired).groupby('reference').difference50_minus_reference_nt.agg(['count','median','min','max']).round(3).to_string(),flush=True)
    print('PASS: frozen model, native reconstruction, scalar mean preservation, fixed telemetry gates, geometry-only comparisons.',flush=True)
if __name__=='__main__':main()
