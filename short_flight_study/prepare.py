"""Freeze inputs and route sampling before observing any navigation outcomes."""
from pathlib import Path
import hashlib, json
import numpy as np
import pandas as pd
from scipy.ndimage import distance_transform_edt, gaussian_filter, map_coordinates
from scipy.optimize import nnls

ROOT = Path(__file__).resolve().parent
WORK = ROOT.parent
PROJECT = Path('/Users/mehulbandhu/Projects/orca-magnav-drive')
CAL = WORK/'interference_study/calibration_0038/results/revised_calibration'
SEED = 2026120101

def transform(w):
    return np.array([[np.exp(w[3]),w[5],w[6]],[0,np.exp(w[4]),w[7]],[0,0,np.exp(-w[3]-w[4])]])

def noise_fit(flight, start, end):
    d = pd.read_csv(CAL/f'flight_{flight}_corrected_native.csv')
    a = d[(d.t>=start)&(d.t<end)&(d.ina_a>12)]
    v = a.groupby(a.t.astype(int)).corrected_total_nt.mean().to_numpy()
    lags = np.array([1,2,5,10,20,30,60])
    lags = lags[lags < len(v)//2]
    gamma = np.array([np.mean((v[k:]-v[:-k])**2)/2 for k in lags])
    design = 1-np.exp(-lags[:,None]/np.array([5.,60.]))
    variance = nnls(design,gamma)[0]
    return dict(flight=flight, seconds=len(v), observed_native_sd_nt=float(a.corrected_total_nt.std()),
                observed_one_second_sd_nt=float(v.std()), lags_s=lags.tolist(), semivariogram_nt2=gamma.tolist(),
                ou_sigma_nt=np.sqrt(variance).tolist(), ou_tau_s=[5.,60.])

def path(length, theta, phase, bend, step=5.):
    """Smooth bent paths of exactly the requested arc length; no preferred map direction."""
    s = np.linspace(0,length,int(np.ceil(length/step))+1)
    angle = theta + bend*np.sin(2*np.pi*s/max(length,1)+phase)
    ds = np.diff(s)
    xy = np.vstack([np.zeros(2),np.cumsum(ds[:,None]*np.c_[np.cos(angle[:-1]),np.sin(angle[:-1])],axis=0)])
    return s,xy

def main():
    if (ROOT/'PROTOCOL.json').exists():
        print('Frozen inputs already exist; leaving them unchanged.'); return
    source = PROJECT/'present/data/truth80.npz'
    d = np.load(source)
    x,y = d['x']*1000,d['y']*1000
    z = d['map80'].copy()
    valid = np.isfinite(z)
    gy,gx = np.gradient(np.where(valid,z,0).astype(float),100.)
    # Map classification only: suppress interpolation-scale edges and exclude mask boundaries.
    grad = gaussian_filter(np.hypot(gx,gy),5.)
    safe = distance_transform_edt(valid)>65
    cuts = np.quantile(grad[safe],[1/3,2/3])
    np.savez_compressed(ROOT/'data/map.npz',x=x,y=y,z=z,dz=d['dz'],valid=valid,gradient=grad,
                        lon0=d['lon0'],lat0=d['lat0'],cuts=cuts)
    f37 = noise_fit(37,20,330)
    f39 = noise_fit(39,5,33)
    f = pd.read_csv(CAL/'flight_37_corrected_native.csv')
    quiet = pd.read_csv(CAL/'flight37_quiet_totals.csv')
    diffs=[]
    for q in quiet.itertuples():
        v=f.loc[(f.t>=q.start_s)&(f.t<q.end_s),'corrected_total_nt'].to_numpy()
        diffs.extend(np.diff(v)/np.sqrt(2))
    white=float(np.std(diffs))
    boots=np.load(CAL/'bootstrap_parameters.npz')['parameters']
    v=f.loc[(f.t>=88)&(f.t<98),['bx_ut','by_ut','bz_ut']].to_numpy()
    nominal=np.linalg.norm((v-np.array(json.loads((CAL/'model.json').read_text())['offset_ut']))@
                           np.array(json.loads((CAL/'model.json').read_text())['matrix']).T,axis=1).mean()*1000
    offsets=np.array([np.linalg.norm((v-w[:3])@transform(w).T,axis=1).mean()*1000-nominal for w in boots])
    # Use an explicitly conservative symmetric envelope, not an absolute accuracy estimate.
    bias_sigma=max(500.,float(np.std(offsets)))
    nm=dict(flight37=f37,flight39=f39,quiet_first_difference_sigma_nt=white,
            native_pair_hz=float(1/np.median(np.diff(f.t))),
            bootstrap_offset_sd_nt=float(offsets.std()),bootstrap_offset_percentiles_nt=np.percentile(offsets,[2.5,50,97.5]).tolist(),
            assumed_flight_bias_sigma_nt=bias_sigma,
            interpretation='Flight variation includes real spatial field and motion. OU fit is an empirical conservative scenario, not identified intrinsic sensor noise. Quiet first differences are not a whiteness proof. Absolute gain remains uncalibrated.')
    (ROOT/'data/noise_model.json').write_text(json.dumps(nm,indent=2))
    np.save(ROOT/'data/bootstrap_offsets_nt.npy',offsets)
    rng=np.random.default_rng(SEED)
    coords=np.argwhere(safe)
    pools=[coords[np.digitize(grad[safe],cuts)==i] for i in range(3)]
    rows=[]; arrays={}
    for length in [500,1000,2000,3000,4000,5000]:
        for group,name in enumerate(['shallow','medium','sharp']):
            for rep in range(10):
                i,j=pools[group][rng.integers(len(pools[group]))]
                theta,phase,bend=rng.uniform(0,2*np.pi),rng.uniform(0,2*np.pi),rng.uniform(.15,.65)
                s,rel=path(length,theta,phase,bend)
                xy=rel+np.array([x[j],y[i]])
                yy=(xy[:,1]-y[0])/100;xx=(xy[:,0]-x[0])/100
                g=map_coordinates(grad,[yy,xx],order=1)
                ident=len(rows)
                # Prior boxes are a fixed geographic tiling, never centred on the true position.
                rows.append(dict(route=ident,length_m=length,regime=name,rep=rep,x0_m=x[j],y0_m=y[i],
                                 heading_rad=theta,phase=phase,bend_rad=bend,gradient_nt_per_km=float(np.median(g)*1000),
                                 nominal_seconds=length/5+10))
                arrays[f'route_{ident}']=np.c_[s,xy]
    pd.DataFrame(rows).to_csv(ROOT/'routes.csv',index=False)
    np.savez_compressed(ROOT/'data/routes.npz',**arrays)
    protocol=dict(created='2026-12-01',seed=SEED,route_count=180,lengths_m=[500,1000,2000,3000,4000,5000],
        per_length_per_regime=10,regimes='Terciles of 1 km-smoothed gradient at the random start; route median gradient also reported. Categories may overlap along a moving route.',
        speed_m_s=5.,ramp_s=10.,endurance_flag_s=300.,dt_s=5.,map_reference_agl_m=80.,map_grid_m=100.,
        full_survey_area_km2=float(valid.sum()*.01),
        map_source=str(source),map_source_sha256=hashlib.sha256(source.read_bytes()).hexdigest(),
        map_description='GSI Block-8 gradient-enhanced anomaly; 100 m reprojection of 37.5 m raster from 300 m flight lines. Survey draped around 80 m, not a measured surface-height map. IGRF/core-field removal assumed.',
        native_gsi_sha256=hashlib.sha256(Path('/Users/mehulbandhu/Downloads/MAGNETIC/GRIDS/GEOTIFF/TAIL_TMI_GE.tiff').read_bytes()).hexdigest(),
        nominal_noise='Flight37 fitted coloured variation + 500 nT flight offset prior + 100 nT fixed spatial map mismatch, 300 m correlation scale.',
        quiet_hypothesis='25 nT and 50 nT OU components at 5 and 60 s: an improvement target, NOT a measured full-flight quiet noise model.',
        imu=dict(accel_white_asd_m_s2_sqrt_hz=.0004*9.80665,gyro_white_asd_deg_s_sqrt_hz=.005,
                 residual_body_accel_bias_sigma_m_s2=.02,effective_gravity_leak_sigma_m_s2=.02,gravity_leak_tau_s=60.,
                 initial_heading_sigma_deg=3.,residual_yaw_gyro_bias_sigma_deg_s=.01,
                 initial_velocity_sigma_m_s=.1,known_start_sigma_m=5.,
                 provenance='MPU6000 typical datasheet white noise only; post-calibration bias, yaw error and bounded gravity leakage are explicit engineering assumptions, not measured from Flight37. Planar attitude-stabilised inertial model, not a validated full 6DOF Pixhawk emulator.'),
        priors=['known_start','10km_tile','50km_tile','full_survey'],
        particles=dict(known_start=8192,**{'10km_tile':16384,'50km_tile':32768,'full_survey':131072}),
        aggregation='Causal non-overlapping 5 s packets, made from five 1 s sub-readings. Filter uses a matching moving-path mean. No independent-sample assumption for coloured errors.',
        success=dict(endpoint_thresholds_m=[25,50,100,200],fix_radius95_m=100,confirmation_s=20,
                     acquisition='At least 20 s continuously reporting a 95% radius <=100 m, with actual error <=100 m throughout. Truth used only in scoring.',
                     false_confidence='Any report with radius95<=100m but actual error>100m; also evaluate 95% empirical containment.'),
        numerical_audit='Fresh particle seed and doubled particle counts on rep=0 routes. A particle posterior can lose modes; confidence is provisional until coverage and seed stability are checked.',
        sensitivities='Predeclared rep=0 routes: ideal map, low-drift quiet hypothesis, Flight39 variation, 60m lower-height first-order mismatch, and half/double IMU bias.',
        selection='Choose one 1.5 km bent route from map-only minimum eigenvalue of centred 2D field gradients; freeze region before navigation outcomes. Confirm with fresh motion/noise seeds; report all seeds.',
        limitations=['No field-validated navigation claim','No terrain/access/permission or endurance validation','5 km at 5 m/s exceeds the assumed short-flight endurance','No truth positions or velocities are supplied to the estimator after launch','Synthetic mismatch and IMU assumptions require sensitivity analysis'])
    (ROOT/'PROTOCOL.json').write_text(json.dumps(protocol,indent=2))
    print(json.dumps(nm,indent=2));print('Frozen:',len(rows),'routes; cuts nT/km',cuts*1000)

if __name__=='__main__':main()
