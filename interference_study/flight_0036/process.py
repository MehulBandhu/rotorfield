"""Flight 36 MMC5983MA: verify pairing, then test scalar interference predictors."""
from pathlib import Path
import json, hashlib, sys, base64
import numpy as np
import pandas as pd
from scipy import signal
import scipy
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

ROOT=Path(__file__).resolve().parent
SOURCE=ROOT/'input/flight_0036'
OUT=ROOT/'results'
FS=40.
INTERVALS=[(80,132),(192,234)]
FEATURES=['roll','pitch','sin_yaw','cos_yaw','ina_a','pwm_c1','pwm_c2','pwm_c3']
MODELS={'current':[4], 'attitude':list(range(4)), 'attitude_current':list(range(5)),
        'attitude_current_pwm':list(range(8))}

def rms(v):return float(np.sqrt(np.mean(np.asarray(v)**2)))
def bp(v,band=(.3,8)):
    return signal.sosfiltfilt(signal.butter(3,band,fs=FS,btype='bandpass',output='sos'),v,axis=0)
def fit(x,y):
    mu=x.mean(0);sd=x.std(0)
    assert np.all(sd>1e-9)
    z=np.c_[np.ones(len(x)),(x-mu)/sd]
    w,_,rank,s=np.linalg.lstsq(z,y,rcond=None)
    assert rank==z.shape[1]
    beta=w[1:]/sd
    return float(w[0]-mu@beta),beta,float(s[0]/s[-1])
def self_check():
    rng=np.random.default_rng(36);x=rng.normal(size=(500,3));x[:,1]+=2*x[:,0]
    w=np.array([3.,7.,-2.]);b,c,_=fit(x,5+x@w)
    assert np.allclose(c,w) and np.isclose(b,5)
    # Opposite bridge polarities cancel a static bridge offset, retaining the field.
    field=np.array([2.,-3.,5.]);offset=np.array([10.,2.,-4.])
    assert np.allclose(((field+offset)-(-field+offset))/2,field)

def main():
    OUT.mkdir(exist_ok=True)
    md=json.loads((SOURCE/'mag_aligned.json').read_text());meta=json.loads((SOURCE/'meta.json').read_text())
    assert meta['session']=='flight_0036' and md['magnetometer']=='MMC5983MA'
    raw=pd.read_csv(SOURCE/'mmc5983.csv');d=pd.read_csv(SOURCE/'mag_aligned.csv')
    settings=md['magnetometer_settings'];gain=settings['nt_per_count']/1000
    assert np.all(np.diff(raw.seq)==1) and np.all(raw.pol.to_numpy()[:-1]*raw.pol.to_numpy()[1:]==-1)
    values=raw[['x','y','z']].to_numpy();pol=raw.pol.to_numpy()
    signed=pol[:,None]*(values-settings['null_count'])*gain
    pair=(signed[:-1]+signed[1:])/2
    pt=(raw.t_trig.to_numpy()[:-1]+raw.t_trig.to_numpy()[1:])/2+settings['conversion_s']/2
    pe=float(np.max(abs(pair-d[['bx_ut','by_ut','bz_ut']].to_numpy())))
    te=float(np.max(abs(pt-d.t_mono)))
    assert pe<1e-5 and te<1e-6
    assert np.max(abs(np.linalg.norm(pair,axis=1)-d.btot_ut))<1e-5
    # Every other sliding pair has disjoint raw measurements; no sample is shared.
    n=pair[::2];nt=pt[::2]-d.t_mono.iloc[0]
    native=pd.DataFrame(n,columns=['bx_ut','by_ut','bz_ut']);native.insert(0,'t',nt)
    native['btot_ut']=np.linalg.norm(n,axis=1)
    for col in ['ina_a','roll','pitch','yaw','p','q','r','mag_temp_c','armed']+[f'pwm{i}' for i in range(1,5)]:
        valid=d[['t',col]].dropna()
        native[col]=np.interp(nt,valid.t,np.unwrap(valid[col]) if col=='yaw' else valid[col],left=np.nan,right=np.nan)
    native.to_csv(OUT/'nonoverlapping_pairs.csv',index=False)
    needed=['btot_ut','roll','pitch','yaw','ina_a']+[f'pwm{i}' for i in range(1,5)]
    valid=native.dropna(subset=needed)
    assert np.max(np.diff(valid.t))<.04
    fine=np.arange(np.ceil(valid.t.min()*80),np.floor(valid.t.max()*80))/80
    matrix=np.column_stack([np.interp(fine,valid.t,valid[c]) for c in needed])
    matrix=signal.sosfiltfilt(signal.butter(6,12,fs=80,output='sos'),matrix,axis=0)[::2]
    t=fine[::2];g=pd.DataFrame(matrix,columns=needed)
    g['sin_yaw']=np.sin(g.yaw);g['cos_yaw']=np.cos(g.yaw)
    contrast=g[[f'pwm{i}' for i in range(1,5)]].to_numpy()@np.array([[1,1,1],[-1,1,-1],[1,-1,-1],[-1,-1,1]])/4
    for j in range(3):g[f'pwm_c{j+1}']=contrast[:,j]
    x=g[FEATURES].to_numpy();y=g.btot_ut.to_numpy()*1000
    masks=[(t>=a)&(t<b) for a,b in INTERVALS];active=masks[0]|masks[1]
    rows=[];oof={};models={};coefrows=[]
    # Run-to-run transfer is primary; frequency and time-block checks are sensitivities.
    for band in [(.3,8),(.3,3),(3,8)]:
        xf=bp(x,band);yf=bp(y,band)
        for k,test in enumerate(masks):
            train=masks[1-k]
            for name,cols in MODELS.items():
                intercept,beta,cond=fit(xf[train][:,cols],yf[train])
                pred=intercept+xf[test][:,cols]@beta
                rows.append(dict(test_run=k+1,train_run=2-k,model=name,band=f'{band[0]}-{band[1]}',n=int(test.sum()),
                    raw_rms_nt=rms(yf[test]),residual_rms_nt=rms(yf[test]-pred),condition=cond))
                if band==(.3,8):
                    oof.setdefault(name,np.full(len(t),np.nan))[test]=yf[test]-pred
                    ec=[j for j,c in enumerate(cols) if c>=4]
                    correction=xf[test][:,[cols[j] for j in ec]]@beta[ec] if ec else np.zeros(test.sum())
                    oof.setdefault(name+'_electrical',np.full(len(t),np.nan))[test]=correction
                    for j,c in enumerate(cols):coefrows.append(dict(test_run=k+1,model=name,feature=FEATURES[c],nt_per_unit=beta[j]))
    cv=pd.DataFrame(rows);cv.to_csv(OUT/'cross_run_validation.csv',index=False)
    pd.DataFrame(coefrows).to_csv(OUT/'cross_run_coefficients.csv',index=False)
    xf,yf=bp(x),bp(y)
    blocked=[]
    for k,(a,b) in enumerate([(80,96),(96,114),(114,132),(192,206),(206,220),(220,234)]):
        test=(t>=a)&(t<b);train=active&((t<a-8)|(t>=b+8))
        for name,cols in MODELS.items():
            it,be,co=fit(xf[train][:,cols],yf[train])
            blocked.append(dict(fold=k,model=name,n=int(test.sum()),residual_rms_nt=rms(yf[test]-it-xf[test][:,cols]@be)))
    pd.DataFrame(blocked).to_csv(OUT/'blocked_validation.csv',index=False)
    export=pd.DataFrame({'t':t,'btot_resampled_ut':y/1000,'ina_a':g.ina_a,'evaluation':active.astype(int),'btot_band_nt':yf})
    for name,cols in MODELS.items():
        export[name+'_oof_residual_nt']=oof[name]
        export[name+'_electrical_band_nt']=oof[name+'_electrical']
        export[name+'_candidate_ut']=(y-oof[name+'_electrical'])/1000
        it,be,co=fit(xf[active][:,cols],yf[active]);models[name]=dict(features=[FEATURES[c] for c in cols],coefficients=be.tolist(),intercept=it,condition=co)
    export.to_csv(OUT/'experimental_processing_40hz.csv',index=False)
    primary=cv[cv.band=='0.3-8']
    summary=primary.groupby('model').apply(lambda s:np.sqrt(np.average(s.residual_rms_nt**2,weights=s.n)),include_groups=False).to_dict()
    stats=[]
    for name,a,b in [('pre',5,28),('between',154,163),('post',268,287),('hover_A',80,132),('hover_B',192,234)]:
        s=native[native.t.between(a,b)]
        stats.append(dict(interval=name,start=a,end=b,samples=len(s),mean_ut=float(s.btot_ut.mean()),std_nt=float(s.btot_ut.std()*1000),current_mean_a=float(s.ina_a.mean()),current_std_a=float(s.ina_a.std())))
    audit=dict(session='flight_0036',sensor='MMC5983MA',mount='about 60 cm forward on boom (user)',
        handling_between_runs='not confirmed',archive_sha256=hashlib.sha256(Path('/Users/mehulbandhu/Downloads/f450_mag_flight_0036_full.zip').read_bytes()).hexdigest(),
        input_sha256={f:hashlib.sha256((SOURCE/f).read_bytes()).hexdigest() for f in ['meta.json','mag_aligned.json','mag_aligned.csv','mmc5983.csv','ina260.csv']},
        duration_s=float(d.t.iloc[-1]),raw_samples=len(raw),aligned_samples=len(d),nonoverlapping_pairs=len(n),pair_field_error_ut=pe,pair_time_error_s=te,
        raw_rate_hz=float(1/np.median(np.diff(raw.t_trig))),disjoint_pair_rate_hz=float(1/np.median(np.diff(nt))),
        native_pair_max_gap_s=float(np.max(np.diff(nt))),intervals=INTERVALS,band_hz=[.3,8],sampling_hz=FS,
        arm_edges=d.loc[d.armed.diff().fillna(0)!=0,['t','armed']].to_dict('records'),interval_stats=stats,cross_run_summary_nt=summary,
        scalar_raw_band_rms_nt=rms(yf[active]),ina_negative_samples=int((d.ina_a<0).sum()),ina_min_a=float(d.ina_a.min()),ina_max_a=float(d.ina_a.max()),
        lidar_ge179_samples=int((d.lidar_m>=179).sum()),software=dict(python=sys.version,numpy=np.__version__,scipy=scipy.__version__,pandas=pd.__version__),
        status='Experimental only: no absolute or DC correction validated; no prior-flight coefficients used',
        method='Disjoint SET/RESET pairs; 80 Hz interpolation, 12 Hz lowpass before decimation to 40 Hz; zero-phase third-order 0.3–8 Hz Butterworth; train on one hover, test on the other')
    (OUT/'audit.json').write_text(json.dumps(audit,indent=2));(OUT/'models.json').write_text(json.dumps({'status':audit['status'],'all_interval_exploratory_fits':models},indent=2))
    fig,ax=plt.subplots(4,1,figsize=(12,10),sharex=True,layout='constrained')
    ax[0].plot(d.t,d.btot_ut,lw=.6);ax[0].set_ylabel('|B| (µT)')
    ax[1].plot(d.t,d.ina_a,lw=.6);ax[1].set_ylabel('Discharge (A)')
    for c in ['roll','pitch','yaw']:ax[2].plot(d.t,np.degrees(d[c]-(d[c].median() if c=='yaw' else 0)),label=c if c!='yaw' else 'relative yaw',lw=.6)
    ax[2].legend(ncol=3);ax[2].set_ylabel('Attitude (deg)')
    ax[3].plot(d.t,d.lidar_m.clip(upper=2),lw=.6);ax[3].set_ylabel('Lidar clipped at 2m');ax[3].set_xlabel('Session time (s)')
    for axis in ax:
        for a,b in INTERVALS:axis.axvspan(a,b,alpha=.1,color='green')
        axis.grid(alpha=.2)
    fig.suptitle('Flight 36 — MMC5983MA total magnitude; green intervals used for transfer tests')
    fig.savefig(OUT/'overview.png',dpi=150);plt.close(fig)
    fig,ax=plt.subplots(1,2,figsize=(12,4),layout='constrained')
    for k,m in enumerate(masks):
        ax[k].plot(t[m],yf[m],label='Measured 0.3–8 Hz',lw=.7,alpha=.6)
        for name in ['attitude','attitude_current','attitude_current_pwm']:ax[k].plot(t[m],oof[name][m],label=name,lw=.7)
        ax[k].set_title(f'Hover {k+1}: trained on other hover');ax[k].set_xlabel('Session time (s)');ax[k].set_ylabel('Scalar band / residual (nT)');ax[k].grid(alpha=.2)
    ax[0].legend(fontsize=8);fig.savefig(OUT/'transfer.png',dpi=150);plt.close(fig)
    report(audit,cv)
    print(json.dumps(audit,indent=2));print(primary.to_string(index=False))

def report(a,cv):
    def img(name):return '<img alt="'+name+'" src="data:image/png;base64,'+base64.b64encode((OUT/name).read_bytes()).decode()+'">'
    pooled=a['cross_run_summary_nt']
    gain=100*(1-pooled['attitude_current_pwm']/pooled['attitude'])
    table=cv[cv.band=='0.3-8'][['train_run','test_run','model','raw_rms_nt','residual_rms_nt']].round(2).to_html(index=False)
    stats=pd.DataFrame(a['interval_stats']).round(3).to_html(index=False)
    text=f'''<!doctype html><html lang="en"><meta charset="utf-8"><title>Flight 36 processing</title><style>body{{font:17px/1.6 system-ui;max-width:1100px;margin:35px auto;padding:20px;color:#24374b}}img{{width:100%}}table{{border-collapse:collapse;width:100%}}td,th{{border:1px solid #ddd;padding:8px}}code{{background:#eee}}h1{{line-height:1.2}}</style>
    <h1>Flight 36: MMC5983MA three-axis analysis</h1><p>30 November 2026. Mounted about 60 cm forward on a boom. Flight 36 only; no coefficients from earlier recordings.</p>
    <p><strong>These are exploratory band-limited transfer results, not a calibrated or independently verified Earth-field measurement.</strong></p>
    <p>Unlike the previous broken-Z sensor, all three components exist here. Their Euclidean norm is the measured total magnitude. Raw gains, unequal sensitivities, hard/soft iron and boom/environment changes can still produce orientation effects; no absolute calibration is presumed.</p>
    <p>Across the two held-out hovers, 0.3–8 Hz scalar RMS is <strong>{a["scalar_raw_band_rms_nt"]:.1f} nT measured</strong>, <strong>{pooled["attitude"]:.1f} nT after attitude modelling</strong>, and <strong>{pooled["attitude_current_pwm"]:.1f} nT after adding current and PWM</strong>. The additional electrical-feature improvement is only {gain:.2f}%, and the combined model worsens the first hover. No electrical model is accepted as a verified correction.</p><h2>Acquisition verified</h2><p>24,384 alternating SET/RESET readings produce 24,383 overlapping exported pairs. I independently reconstructed every vector to within {a['pair_field_error_ut']:.2g} µT and its timestamp to within {a['pair_time_error_s']*1e6:.2f} µs. One pair averages two signed readings at the mean conversion midpoint. I then retain every other pair: 12,192 disjoint pairs at approximately {a['disjoint_pair_rate_hz']:.2f} Hz, with no shared raw reading between neighbouring retained pairs. Disjoint pairs can still have temporally correlated environmental signal; they are not asserted statistically independent.</p>
    <p>The recorded rate is approximately {a['raw_rate_hz']:.2f} raw measurements/s, lower than the nominal metadata setting. Pairing removes the bridge offset under the usual SET/RESET model; it does not remove external drone interference. See the <a href="https://cdn.sparkfun.com/assets/a/b/7/7/2/19921-09102019_MMC5983MA_Datasheet_Rev_A-1635338.pdf">MEMSIC manufacturer datasheet, SET/RESET offset removal</a>.</p>
    {img('overview.png')}<h2>Operating intervals</h2><p>There are three arm/disarm cycles. The first is a short ground run; the longer runs contain lift and hover. Hover A is 80–132 s and B is 192–234 s, chosen from sustained high current with margins before landing. Lidar includes invalid 180 m readings, so it is not fitted as a magnetic predictor. Position is zero/no fix. Handling between runs has not been confirmed.</p>{stats}
    <p>The motors-off magnitude changes by about 1.8 µT after the last landing. This survives SET/RESET reconstruction. It cannot be attributed solely to instantaneous current, since current has returned close to idle. Possible causes include changed position/pose in a local field gradient, changed magnetic configuration or sensor effects. No artificial offset is applied to align those baselines.</p>
    <h2>Test method</h2><p>Disjoint native pairs are interpolated at 80 Hz, filtered at 12 Hz before decimation to 40 Hz. A third-order zero-phase Butterworth bandpass isolates 0.3–8 Hz in both magnitude and predictors. Downsampling/low-pass noise reduction is not credited as interference removal. Higher-frequency interference and DC bias are outside the result.</p>
    <p>Primary evaluation trains on one hover and tests on the other. Model coefficients, intercept and feature scaling come only from training samples. Current-only, attitude-only, attitude plus current, and attitude plus current plus three independent PWM contrasts are compared. The attitude features are roll, pitch, sin(yaw), cos(yaw). The motor contrasts are algebraic differences of output channels, not per-motor current or RPM. Total-field magnitude does not require knowing board axes, but an empirical attitude regressor can absorb real spatial signal and mounting/calibration errors.</p>
    <p>Reported RMS is scalar magnitude residual in nT, not the two-component metric used for Flight 35. A direct sensor-quality comparison with Flight 35's numbers would be invalid. Filtering uses the full continuous session; the two hover intervals are separated by a 60 s gap, limiting filter-tail coupling. Six within-session blocked tests with an 8 s guard and separate frequency-band checks are also saved.</p>
    {table}{img('transfer.png')}<h2>Output meaning</h2><p><code>results/experimental_processing_40hz.csv</code> contains the resampled measured magnitude, measured band signal, held-out diagnostic residuals, and held-out electrical-only subtraction candidates. The latter preserve the fitted attitude contribution and the other frequency content of the already low-pass-filtered, resampled trace; they are blank outside evaluated hovers. No total signal is forced flat, no field target such as 41 µT is imposed, and no DC coefficient is extrapolated from ripple fits.</p>
    <p>Current above 15 A remains outside the previously documented INA260 continuous rating; calibration accuracy there is unverified. Current sign is retained, including negative discharge transients. Scalar correction may suppress real anomalies if those correlate with control inputs. No external reference is available to verify anomaly preservation.</p>
    <h2>Reproduce</h2><p>Run <code>MPLCONFIGDIR=/private/tmp/magnav_mpl /Users/mehulbandhu/Projects/orca-magnav-drive/.venv/bin/python interference_study/flight_0036/process.py</code> from the workspace. NumPy, SciPy, pandas and Matplotlib are used. Source files and archive are fingerprinted in audit.json; no original logs are modified. Self-checks verify coefficient recovery and static SET/RESET offset cancellation.</p></html>'''
    (ROOT/'REPORT.html').write_text(text)

if __name__=='__main__':self_check();main()
