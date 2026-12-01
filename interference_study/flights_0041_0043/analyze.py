"""Audit new raw flights independently; transfer the fixed Flight38 model without refitting."""
from pathlib import Path
import argparse, hashlib, json
import numpy as np
import pandas as pd
from scipy.optimize import least_squares
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.ticker import ScalarFormatter

ROOT=Path(__file__).resolve().parent
CAL=ROOT.parent/'calibration_0038/results/revised_calibration'
MODEL=json.loads((CAL/'model.json').read_text())
OFFSET=np.array(MODEL['offset_ut']);L=np.array(MODEL['matrix'])
CONFIRMATION='User confirmed on 1 December 2026: nothing changed in magnetometer, boom/mount orientation, battery position or wiring from Flights37–39.'

def read(p,name):
    f=p/'mav'/f'{name}.csv'
    return pd.read_csv(f) if f.exists() else pd.DataFrame()

def clock_fit(p):
    ts=read(p,'TIMESYNC');rtt=ts.t_mono-ts.ts1/1e9
    good=(ts.tc1>0)&(ts.ts1>0)&rtt.between(0,.05)
    low=good&(rtt<=rtt[good].quantile(.3))
    fc=ts.loc[low,'tc1'].to_numpy()/1e9
    pi=(ts.loc[low,'ts1'].to_numpy()/1e9+ts.loc[low,'t_mono'].to_numpy())/2
    x0=float(np.median(fc));y=pi-fc
    fit=least_squares(lambda b:(b[0]+b[1]*(fc-x0)-y)/.001,[np.median(y),0],loss='soft_l1')
    b=fit.x
    info=dict(method='TIMESYNC response: remote tc1, echoed local ts1, local receive t_mono; low-RTT robust affine fit',
              responses=int(good.sum()),low_rtt_samples=int(low.sum()),reference_fc_s=x0,
              offset_pi_minus_fc_s=float(b[0]),relative_clock_slope_ppm=float(b[1]*1e6),
              median_rtt_ms=float(rtt[good].median()*1000),
              robust_fit_residual_p90_ms=float(np.percentile(abs(y-(b[0]+b[1]*(fc-x0))),90)*1000))
    def mapped(d):
        d=d.copy()
        if 'time_boot_ms' in d:ft=d.time_boot_ms.to_numpy()/1000
        elif 'time_usec' in d and d.time_usec.max()<1e12:ft=d.time_usec.to_numpy()/1e6
        else:d['sample_t_mono']=d.t_mono;return d
        d['sample_t_mono']=ft+b[0]+b[1]*(ft-x0)
        return d
    assert info['responses']>100 and info['robust_fit_residual_p90_ms']<10
    return mapped,info

def interpolate(d,columns,t,max_gap,unwrap=()):
    out={}
    for name in columns:
        z=d[['sample_t_mono',name]].dropna().sort_values('sample_t_mono').drop_duplicates('sample_t_mono')
        if len(z)<2:out[name]=np.full(len(t),np.nan);continue
        x=z.sample_t_mono.to_numpy();v=z[name].to_numpy()
        if name in unwrap:v=np.unwrap(v)
        y=np.interp(t,x,v,left=np.nan,right=np.nan)
        ix=np.searchsorted(x,t,side='right');ok=(ix>0)&(ix<len(x));gap=np.full(len(t),np.inf)
        gap[ok]=x[ix[ok]]-x[ix[ok]-1]
        y[gap>max_gap]=np.nan;out[name]=y
    return out

def step_value(d,t,col,max_age=2.):
    x=d.sample_t_mono.to_numpy();v=d[col].to_numpy();ix=np.searchsorted(x,t,side='right')-1
    result=np.full(len(t),np.nan);ok=(ix>=0);ok[ok]&=t[ok]-x[ix[ok]]<=max_age
    result[ok]=v[ix[ok]];return result

def apply(v,params=None):
    if params is None:return np.linalg.norm((v-OFFSET)@L.T,axis=1)*1000
    w=params
    mat=np.array([[np.exp(w[3]),w[5],w[6]],[0,np.exp(w[4]),w[7]],[0,0,np.exp(-w[3]-w[4])]])
    return np.linalg.norm((v-w[:3])@mat.T,axis=1)*1000

def block_mean_interval(v,seed):
    # Four to eight blocks in a 2 s interval: a descriptive, conditional interval,
    # not a validated total uncertainty or an independent-sample SEM.
    rng=np.random.default_rng(seed);limits=[]
    for seconds in [.25,.5]:
        k=max(2,int(round(seconds/.024)));starts=np.arange(max(1,len(v)-k+1))
        means=[]
        for _ in range(700):
            ix=np.concatenate([np.arange(a,min(a+k,len(v))) for a in rng.choice(starts,int(np.ceil(len(v)/k)))])[:len(v)]
            means.append(np.mean(v[ix]))
        limits.append(np.percentile(means,[2.5,97.5]))
    return float(min(a[0] for a in limits)),float(max(a[1] for a in limits))

def stats(v):
    v=np.asarray(v);v=v[np.isfinite(v)]
    return dict(n=len(v),mean_nt=float(v.mean()),sd_nt=float(v.std(ddof=1)),
                p05_nt=float(np.quantile(v,.05)),p95_nt=float(np.quantile(v,.95)),
                min_nt=float(v.min()),max_nt=float(v.max()))

def summarize(n):
    p=ROOT/'input'/f'flight_{n:04}';md=json.loads((p/'meta.json').read_text());setting=md['mmc5983']
    raw=pd.read_csv(p/'mmc5983.csv');current=pd.read_csv(p/'ina260.csv');mapped,clock=clock_fit(p)
    assert setting['chip']=='MMC5983MA' and setting['axes']=='xyz'
    assert np.all(np.diff(raw.seq)==1) and np.all(raw.pol.to_numpy()[1:]*raw.pol.to_numpy()[:-1]==-1)
    assert raw[['x','y','z']].ge(0).all().all() and raw[['x','y','z']].lt(262144).all().all()
    signed=raw.pol.to_numpy()[:,None]*(raw[['x','y','z']].to_numpy()-setting['null_count'])*setting['nt_per_count']/1000
    used=len(raw)//2*2;vectors=(signed[:used:2]+signed[1:used:2])/2
    tp=(raw.t_trig.to_numpy()[:used:2]+raw.t_trig.to_numpy()[1:used:2])/2+setting['conversion_s']/2
    origin=tp[0];t=tp-origin;d=pd.DataFrame(vectors,columns=['bx_ut','by_ut','bz_ut'])
    d.insert(0,'t',t);d.insert(1,'t_mono',tp)
    d['raw_total_nt']=np.linalg.norm(vectors,axis=1)*1000;d['corrected_total_nt']=apply(vectors)
    temps=raw.temp_c.to_numpy()[:used].reshape(-1,2);count=np.isfinite(temps).sum(axis=1)
    d['temperature_c']=np.divide(np.nansum(temps,axis=1),count,out=np.full(len(count),np.nan),where=count>0)
    temp_source=d[['t_mono','temperature_c']].dropna().rename(columns={'t_mono':'sample_t_mono'})
    d['temperature_c']=interpolate(temp_source,['temperature_c'],tp,2.)['temperature_c']
    d['sensor_age_s']=tp-(md['start_t_mono']-md['mmc5983_running_for_s'])
    att=mapped(read(p,'ATTITUDE'))
    for k,v in interpolate(att,['roll','pitch','yaw','rollspeed','pitchspeed','yawspeed'],tp,.15,unwrap=['yaw']).items():d[k]=v
    d['gyro_norm_deg_s']=np.degrees(np.linalg.norm(d[['rollspeed','pitchspeed','yawspeed']],axis=1))
    for k in ['roll','pitch','yaw']:d[f'{k}_deg']=np.degrees(d[k])
    current['sample_t_mono']=current.t_mono-md['ina260'].get('current_mid_before_ready_s',0)
    for k,v in interpolate(current,['current_a','voltage_v'],tp,.05).items():d[k]=v
    assert d.current_a.quantile(.1)<0
    d['discharge_a']=-d.current_a
    heartbeat=read(p,'HEARTBEAT');heartbeat['sample_t_mono']=heartbeat.t_mono
    heartbeat['armed']=((heartbeat.base_mode.astype(int)&128)>0).astype(int)
    d['armed']=step_value(heartbeat,tp,'armed',2.5)
    lidar=mapped(read(p,'DISTANCE_SENSOR'));lidar['range_valid']=lidar.current_distance.between(lidar.min_distance,lidar.max_distance)&(lidar.orientation==25)
    # signal_quality=0 means unknown, not an automatic invalid reading.
    lidar['slant_m']=np.where(lidar.range_valid,lidar.current_distance/100,np.nan)
    for k in ['roll','pitch']:
        lidar[k]=interpolate(att,[k],lidar.sample_t_mono.to_numpy(),.15)[k]
    lidar['vertical_m']=lidar.slant_m*np.cos(lidar['roll'])*np.cos(lidar['pitch'])
    lidar['t']=lidar.sample_t_mono-origin
    # Do not bridge invalid readings: nearest range sample and age are retained explicitly.
    xx=lidar.sample_t_mono.to_numpy();ix=np.searchsorted(xx,tp);left=np.clip(ix-1,0,len(xx)-1);right=np.clip(ix,0,len(xx)-1)
    nearest=np.where(abs(xx[left]-tp)<=abs(xx[right]-tp),left,right);age=abs(xx[nearest]-tp)
    d['lidar_valid']=(lidar.range_valid.to_numpy()[nearest])&(age<=.06)
    d['slant_m']=np.where(d.lidar_valid,lidar.slant_m.to_numpy()[nearest],np.nan)
    d['height_m']=np.where(d.lidar_valid,lidar.vertical_m.to_numpy()[nearest],np.nan)
    globalpos=mapped(read(p,'GLOBAL_POSITION_INT'));globalpos['baro_relative_m']=globalpos.relative_alt/1000
    d['baro_relative_m']=interpolate(globalpos,['baro_relative_m'],tp,.4)['baro_relative_m']
    gps=mapped(read(p,'GPS_RAW_INT')).sort_values('sample_t_mono').drop_duplicates('time_usec')
    gps['gps_speed_m_s']=gps.vel/100;gps['gps_hacc_m']=gps.h_acc/1000
    gps['latitude']=gps.lat/1e7;gps['longitude']=gps.lon/1e7
    validgps=(gps.fix_type>=3)&gps.gps_hacc_m.between(.01,10)&gps.latitude.between(-90,90)&(gps.lat!=0)
    gps.loc[~validgps,['latitude','longitude','gps_speed_m_s','gps_hacc_m']]=np.nan
    for k,v in interpolate(gps,['latitude','longitude','gps_speed_m_s','gps_hacc_m'],tp,.65).items():d[k]=v
    la=float(gps.latitude.median());lo=float(gps.longitude.median())
    d['east_m']=(d.longitude-lo)*111319.49*np.cos(np.radians(la));d['north_m']=(d.latitude-la)*111319.49
    local=mapped(read(p,'LOCAL_POSITION_NED'))
    for k in ['vx','vy','vz']:
        if k in local:d[f'ekf_{k}']=interpolate(local,[k],tp,.2)[k]
    # Fixed range/motion criteria determine phase and quiet windows, independently of magnetics.
    moving=(d.armed==1)&(d.discharge_a>12)&(d.height_m>=.5)
    seconds=d.assign(second=np.floor(d.t)).groupby('second').agg(height=('height_m','median'),powered=('discharge_a','median'),armed=('armed','min'),valid=('lidar_valid','mean'))
    flightsecs=seconds[(seconds.height>=.5)&(seconds.powered>12)&(seconds.armed==1)&(seconds.valid>=.8)]
    assert len(flightsecs)>10
    a=float(flightsecs.index.min());b=float(flightsecs.index.max()+1)
    d['in_flight_span']=(d.t>=a)&(d.t<b)&(d.armed==1)&(d.discharge_a>12)
    d['height_qualified_airborne']=d.in_flight_span&(d.height_m>=.5)
    rows=[];selections=[]
    boot=np.load(CAL/'bootstrap_parameters.npz');pars=boot['parameters'];block=boot['block_seconds']
    def window_summary(mask,start,end):
        s=d[mask];v=s[['bx_ut','by_ut','bz_ut']].to_numpy();val=s.corrected_total_nt.to_numpy()
        estimates=np.array([apply(v,w).mean() for w in pars]);limits=[np.percentile(estimates[block==bs],[2.5,97.5]) for bs in [6,12]]
        low,high=block_mean_interval(val,n*10000+int(start*10))
        return dict(flight=n,start_s=start,end_s=end,**stats(val),height_m=float(s.height_m.median()),
                    gps_speed_m_s=float(s.gps_speed_m_s.median()),east_m=float(s.east_m.median()),north_m=float(s.north_m.median()),
                    current_a=float(s.discharge_a.mean()),local_mean_boot_low_nt=low,local_mean_boot_high_nt=high,
                    calibration_model_low_nt=float(min(v[0] for v in limits)),calibration_model_high_nt=float(max(v[1] for v in limits)))
    for start in np.arange(0,np.floor(d.t.max())-1,2):
        mask=(d.t>=start)&(d.t<start+2);s=d[mask];h=lidar[(lidar.t>=start)&(lidar.t<start+2)];hv=h.loc[h.range_valid,'vertical_m'].dropna()
        vals=dict(flight=n,start_s=start,end_s=start+2,n=len(s),gyro_rms_deg_s=float(np.sqrt(np.nanmean(s.gyro_norm_deg_s**2))),
                  roll_sd_deg=float(s.roll_deg.std()),pitch_sd_deg=float(s.pitch_deg.std()),yaw_sd_deg=float(s.yaw_deg.std()),
                  current_sd_a=float(s.discharge_a.std()),range_valid_fraction=float(h.range_valid.mean()) if len(h) else 0.,
                  height_m=float(hv.median()),height_p90_p10_m=float(hv.quantile(.9)-hv.quantile(.1)),
                  gps_speed_m_s=float(s.gps_speed_m_s.median()))
        accepted=(len(s)>=65 and s[['roll','pitch','yaw','discharge_a','gyro_norm_deg_s']].notna().all().all()
                  and vals['gyro_rms_deg_s']<=15 and vals['roll_sd_deg']<=1.5 and vals['pitch_sd_deg']<=1.5
                  and vals['yaw_sd_deg']<=2 and vals['current_sd_a']<=.55 and vals['range_valid_fraction']>=.8
                  and vals['height_p90_p10_m']<=.08 and vals['height_m']>=.25 and s.armed.min()==1 and s.discharge_a.mean()>12)
        vals['accepted']=bool(accepted);selections.append(vals)
        if accepted:rows.append(window_summary(mask,float(start),float(start+2)))
    selection=pd.DataFrame(selections);quiet=pd.DataFrame(rows)
    if quiet.empty:quiet=pd.DataFrame(columns=['flight','start_s','end_s','n','mean_nt','sd_nt','height_m'])
    selection.to_csv(ROOT/'results'/f'flight_{n}_quiet_selection.csv',index=False)
    quiet.to_csv(ROOT/'results'/f'flight_{n}_quiet_windows.csv',index=False)
    highest=selection[(selection.start_s>=a)&(selection.end_s<=b)].sort_values('height_m',ascending=False).iloc[0]
    high_summary=window_summary(d.t.between(highest.start_s,highest.end_s,inclusive='left'),float(highest.start_s),float(highest.end_s))
    high_summary['passes_quiet_criteria']=bool(highest.accepted)
    if len(quiet):
        highquiet=quiet.sort_values('height_m',ascending=False).iloc[0].to_dict()
    else:highquiet=None
    d.to_csv(ROOT/'results'/f'flight_{n}_native.csv',index=False)
    lidar.to_csv(ROOT/'results'/f'flight_{n}_range_samples.csv',index=False)
    rawstats=stats(d.loc[d.height_qualified_airborne,'raw_total_nt']);corstats=stats(d.loc[d.height_qualified_airborne,'corrected_total_nt'])
    bandrows=[];sample_duration=np.r_[np.diff(d.t),np.median(np.diff(d.t))]
    for name,mask in [('powered_span_including_near_ground',d.in_flight_span),('height_at_least_0.5m',d.height_qualified_airborne),
                      ('height_at_least_2m',d.in_flight_span&(d.height_m>=2)),('height_at_least_3m',d.in_flight_span&(d.height_m>=3)),
                      ('height_at_least_4m',d.in_flight_span&(d.height_m>=4)),('height_0.5_to_2m',d.in_flight_span&d.height_m.between(.5,2,inclusive='left'))]:
        if not mask.any():continue
        bandrows.append(dict(flight=n,selection=name,**stats(d.loc[mask,'corrected_total_nt']),
                             sample_equivalent_duration_s=float(sample_duration[mask].sum()),
                             first_s=float(d.loc[mask,'t'].min()),last_s=float(d.loc[mask,'t'].max()),
                             raw_sd_nt=float(d.loc[mask,'raw_total_nt'].std()),
                             median_height_m=float(d.loc[mask,'height_m'].median()),
                             median_reported_gps_speed_m_s=float(d.loc[mask,'gps_speed_m_s'].median())))
    pd.DataFrame(bandrows).to_csv(ROOT/'results'/f'flight_{n}_height_bands.csv',index=False)
    stops=[];off=(d.discharge_a<2).to_numpy();ss=np.flatnonzero(np.diff(np.r_[False,off,False].astype(int))==1);ee=np.flatnonzero(np.diff(np.r_[False,off,False].astype(int))==-1)
    for aa,bb in zip(ss,ee):
        if d.t.iloc[bb-1]-d.t.iloc[aa]<3:continue
        z=d.iloc[aa:bb];stops.append(dict(start_s=float(z.t.iloc[0]),end_s=float(z.t.iloc[-1]),
             duration_s=float(z.t.iloc[-1]-z.t.iloc[0]),current_median_a=float(z.discharge_a.median()),
             corrected_mean_nt=float(z.corrected_total_nt.mean()),corrected_sd_nt=float(z.corrected_total_nt.std()),
             gyro_rms_deg_s=float(np.sqrt(np.mean(z.gyro_norm_deg_s**2))),status='Inferred low-current/motors-off period; contact and transport not independently verified'))
    pd.DataFrame(stops).to_csv(ROOT/'results'/f'flight_{n}_low_current_periods.csv',index=False)
    info=dict(flight=n,complete=md['complete'],record_duration_s=float(t[-1]),raw_readings=len(raw),disjoint_pairs=len(d),
              unused_unpaired_raw_samples=len(raw)-used,raw_sequence_gaps=0,polarity_violations=0,
              raw_dt_max_s=float(np.diff(raw.t_trig).max()),native_median_rate_hz=float(1/np.median(np.diff(tp))),clock=clock,
              configuration_confirmation=CONFIRMATION,calibration='Frozen revised Flight38 static ellipsoid, no refitting; transferred nominal gain convention, not absolute field calibration',
              calibration_model_sha256=hashlib.sha256((CAL/'model.json').read_bytes()).hexdigest(),
              airborne_span_s=[a,b],airborne_span_duration_s=b-a,airborne_raw=rawstats,airborne_corrected=corstats,
              primary_airborne_definition='Inside height-inferred flight envelope, armed, discharge>12A, valid projected lidar height>=0.5m. Near-ground samples retained separately, not pooled as airborne noise.',
              height_bands=bandrows,low_current_periods=stops,
              sd_reduction_percent=100*(1-corstats['sd_nt']/rawstats['sd_nt']),
              lidar_max_slant_m=float(lidar.slant_m.max()),lidar_max_projected_vertical_m=float(lidar.vertical_m.max()),
              highest_two_second_window=high_summary,highest_quiet_window=highquiet,quiet_windows=len(quiet),
              gps=dict(fresh_samples=len(gps),fix_type_counts=gps.fix_type.value_counts().to_dict(),reported_hacc_median_m=float(gps.gps_hacc_m.median()),
                       receiver_uncertainty_not_certified_truth=True,latitude_median=la,longitude_median=lo,
                       flight_east_p05_p95_m=np.nanpercentile(d.loc[d.in_flight_span,'east_m'],[5,95]).tolist(),
                       flight_north_p05_p95_m=np.nanpercentile(d.loc[d.in_flight_span,'north_m'],[5,95]).tolist()),
              warmup_flag=md.get('not_ready_at_start'),temperature_range_c=[float(d.temperature_c.min()),float(d.temperature_c.max())],
              notes=['Quiet uses prior motion/current/height criteria, no magnetic selection. Quiet does not prove a fixed horizontal position.',
                     'Vertical range projects body-down distance with cos(roll)cos(pitch), assuming locally horizontal ground; no boom lever-arm height correction.',
                     'No altitude-to-Z or current-dependent magnetic subtraction. Neither scatter nor mean is a verified field error.',
                     'Calibration bootstrap range is conditional model sensitivity, excludes gain, systematic and spatial error.',
                     'Local 2 s bootstrap intervals are descriptive with few correlated blocks, not total accuracy.',
                     'GPS updates deduplicated by receiver timestamp; metre-class reported accuracy, not RTK truth.',
                     'Logger 120 s readiness flag is a configured threshold, not a demonstrated physical settling requirement.'])
    (ROOT/'results'/f'flight_{n}_summary.json').write_text(json.dumps(info,indent=2,allow_nan=True))
    plot_overview(d,quiet,info);plot_quiet(d,quiet,info,selection)
    print(json.dumps({k:info[k] for k in ['flight','record_duration_s','native_median_rate_hz','airborne_span_s','airborne_raw','airborne_corrected','sd_reduction_percent','lidar_max_slant_m','quiet_windows','highest_two_second_window','highest_quiet_window','gps']},indent=2),flush=True)

def axes_style(axes):
    for ax in np.ravel(axes):ax.grid(alpha=.2);ax.ticklabel_format(axis='y',style='plain',useOffset=False)

def plot_overview(d,q,info):
    n=info['flight'];fig,ax=plt.subplots(5,1,figsize=(13,12),sharex=True,layout='constrained')
    ax[0].plot(d.t,d.raw_total_nt/1000,color='#a5acb5',lw=.55,label='Raw paired magnitude')
    ax[0].plot(d.t,d.corrected_total_nt/1000,color='#167f83',lw=.65,label='Fixed Flight38 calibration')
    ax[0].set_ylabel('Total (µT)');ax[0].legend(ncol=2,fontsize=9)
    ax[1].plot(d.t,np.where(d.in_flight_span,d.corrected_total_nt,np.nan),color='#b7b7b7',lw=.55,label='Powered envelope incl. near-ground transitions')
    ax[1].plot(d.t,np.where(d.height_qualified_airborne,d.corrected_total_nt,np.nan),color='#167f83',lw=.65,label='Valid height ≥0.5 m')
    ax[1].set_ylabel('Corrected total (nT)');ax[1].legend(fontsize=8)
    ax[2].plot(d.t,d.slant_m,color='#c5b9a5',lw=.55,label='Valid body-down slant range')
    ax[2].plot(d.t,d.height_m,color='#a06c28',lw=.8,label='Projected vertical range')
    ground=(d.armed==0)&(d.t<info['airborne_span_s'][0]);base=d.loc[ground,'baro_relative_m'].median()
    if not np.isfinite(base):base=0
    ax[2].plot(d.t,d.baro_relative_m-base,color='#607ba2',lw=.7,label='FC relative altitude, ground offset removed')
    ax[2].set_ylabel('Height (m)');ax[2].legend(ncol=3,fontsize=8)
    for k,c in [('roll','#8a649f'),('pitch','#c27953')]:ax[3].plot(d.t,d[k+'_deg'],c=c,lw=.6,label=k)
    ax[3].set_ylabel('Attitude (°)');ax[3].legend(ncol=2,fontsize=8)
    ax[4].plot(d.t,d.discharge_a,color='#4a6d59',lw=.65,label='INA260 discharge current');ax[4].set_ylabel('Current (A)');ax[4].set_xlabel('Time from first disjoint pair (s)')
    for r in q.itertuples():
        for a in ax:a.axvspan(r.start_s,r.end_s,color='#70ae77',alpha=.13)
    high=info['highest_two_second_window']
    ax[2].axvspan(high['start_s'],high['end_s'],color='#dcae45',alpha=.5)
    axes_style(ax)
    fig.suptitle(f'Flight {n} — native disjoint pairs; frozen calibration; green = independently selected quiet windows',fontsize=14)
    fig.savefig(ROOT/'figures'/f'flight_{n}_overview.png',dpi=165);plt.close(fig)

def plot_quiet(d,q,info,selection):
    n=info['flight']
    a,b=info['airborne_span_s']
    chosen=selection[(selection.start_s>=a)&(selection.end_s<=b)].sort_values('height_m',ascending=False).head(4).sort_values('start_s')
    fig,axes=plt.subplots(len(chosen),2,figsize=(12,max(3,2.6*len(chosen))),layout='constrained',squeeze=False)
    for ax,r in zip(axes,chosen.itertuples()):
        s=d[d.t.between(r.start_s,r.end_s,inclusive='left')]
        ax[0].plot(s.t,s.corrected_total_nt,'.-',ms=2,lw=.6,color='#167f83')
        mean=s.corrected_total_nt.mean();sd=s.corrected_total_nt.std()
        ax[0].axhline(mean,c='#777',ls='--',lw=.7)
        ax[0].set(title=f'{r.start_s:.0f}–{r.end_s:.0f} s · {r.height_m:.2f} m · mean {mean:,.1f} nT · SD {sd:.1f} nT',ylabel='Corrected field (nT)',xlabel='Recording time (s)')
        ax[0].set_ylim(mean-max(75,4*sd),mean+max(75,4*sd))
        ax[1].hist(s.corrected_total_nt,bins=14,color='#167f83',alpha=.7);ax[1].set(xlabel='Corrected field (nT)',ylabel='Native pairs')
    axes_style(axes)
    for ax in axes[:,1]:ax.ticklabel_format(axis='x',style='plain',useOffset=False)
    fig.suptitle(f'Flight {n} — four highest 2 s windows, selected by height; NOT strict quiet hovers',fontsize=14)
    fig.savefig(ROOT/'figures'/f'flight_{n}_highest_windows.png',dpi=165);plt.close(fig)

def selfcheck():
    field=np.array([34.,-22.,16.]);offset=np.array([2.,-4.,3.])
    pol=np.array([1.,-1.]);readings=pol[:,None]*field+offset
    assert np.allclose((pol[:,None]*readings).mean(axis=0),field)
    assert np.isclose(np.linalg.det(L),1.)
    d=pd.DataFrame({'sample_t_mono':[0.,.1,2.],'a':[0.,1.,2.]})
    z=interpolate(d,['a'],np.array([.05,1.]),.2)['a'];assert z[0]==.5 and np.isnan(z[1])
    print('PASS: SET/RESET offset cancellation, calibration determinant, no interpolation across gaps')

if __name__=='__main__':
    ap=argparse.ArgumentParser();ap.add_argument('flight',type=int,choices=[43,41]);args=ap.parse_args()
    selfcheck();summarize(args.flight)
