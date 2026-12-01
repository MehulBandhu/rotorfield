"""Flight 35 only: auditable two-axis interference experiments, not absolute calibration."""
from pathlib import Path
import argparse
import hashlib
import json
import sys

import numpy as np
import pandas as pd
from scipy import signal
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

HERE = Path(__file__).resolve().parent
FS = 100.0
BAND = (0.3, 10.0)
FEATURES = ['roll', 'pitch', 'sin_yaw', 'cos_yaw', 'ina_a', 'pwm_c1', 'pwm_c2', 'pwm_c3']
MODELS = {'attitude': list(range(4)), 'attitude_current': list(range(5)),
          'attitude_pwm': [0, 1, 2, 3, 5, 6, 7], 'attitude_current_pwm': list(range(8))}


def bandpass(x, band=BAND):
    return signal.sosfiltfilt(signal.butter(3, band, btype='bandpass', fs=FS, output='sos'), x, axis=0)


def fit(x, y):
    mean, scale = x.mean(0), x.std(0)
    assert np.all(scale > 1e-10), 'Unexcited predictor'
    z = (x - mean) / scale
    w, _, rank, singular = np.linalg.lstsq(np.c_[np.ones(len(z)), z], y, rcond=None)
    assert rank == z.shape[1] + 1, 'Rank deficient design'
    coef = w[1:] / scale[:, None]
    return w[0] - mean @ coef, coef, float(singular[0] / singular[-1])


def rms(x):
    return float(np.sqrt(np.mean(np.asarray(x) ** 2)))


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def prepare_grid(d):
    required = ['t', 'bx_ut', 'by_ut', 'roll', 'pitch', 'yaw', 'ina_a', 'p', 'q', 'r'] + [f'pwm{i}' for i in range(1, 5)]
    valid = d[required].dropna()
    assert valid.t.diff().dropna().max() < .02
    # Interpolate at 200 Hz, low-pass before decimating to avoid added downsampling aliases.
    fine = np.arange(np.ceil(valid.t.min() * 200), np.floor(valid.t.max() * 200)) / 200
    values = np.column_stack([np.interp(fine, valid.t, np.unwrap(valid[c]) if c == 'yaw' else valid[c]) for c in required[1:]])
    values = signal.sosfiltfilt(signal.butter(6, 40, fs=200, output='sos'), values, axis=0)
    t, g = fine[::2], pd.DataFrame(values[::2], columns=required[1:])
    g['sin_yaw'], g['cos_yaw'] = np.sin(g.yaw), np.cos(g.yaw)
    pwm = g[[f'pwm{i}' for i in range(1, 5)]].to_numpy()
    contrasts = pwm @ np.array([[1,1,1],[-1,1,-1],[1,-1,-1],[-1,-1,1]]) / 4
    for i in range(3): g[f'pwm_c{i+1}'] = contrasts[:, i]
    return t, g


def main(source):
    out = HERE / 'results'
    out.mkdir(exist_ok=True)
    d = pd.read_csv(source / 'mag_aligned.csv')
    meta = json.loads((source / 'mag_aligned.json').read_text())
    assert json.loads((source/'meta.json').read_text())['session']=='flight_0035', 'This study is restricted to Flight 35'
    assert meta['rm3100']['axes'] == 'xy'
    assert d.t.is_monotonic_increasing and not d.t.duplicated().any()
    assert np.max(np.abs(np.hypot(d.bx_ut, d.by_ut) - d.bxy_ut)) < 2e-5
    raw_i = pd.read_csv(source / 'ina260.csv')
    raw_m = pd.read_csv(source / 'rm3100.csv')
    audit = {'source': str(source.resolve()), 'input_sha256': {}, 'rows': len(d),
             'duration_s': float(d.t.iloc[-1]), 'method': 'interpolate at 200 Hz, sixth-order 40 Hz low-pass then decimate to 100 Hz; third-order Butterworth 0.3–10 Hz zero-phase; 5 contiguous 12 s test blocks over 20–80 s, 8 s exclusion around each test block; ordinary least squares with training-only normalization',
             'band_hz': BAND, 'analysis_interval_s': [20, 80], 'guard_s': 8,
             'axis_assignment': 'not assumed by empirical nuisance model; no Z reconstructed',
             'limitations': ['one flight; no clean external reference or valid position',
                 'band-limited prediction error is not absolute magnetic accuracy',
                 'PWM is a command proxy, not current or RPM',
                 'coefficients can absorb boom motion, attitude error, and real spatial field changes',
                 'current exceeds continuous sensor rating; no independent current calibration']}
    import scipy
    audit['software']={'python':sys.version,'numpy':np.__version__,'pandas':pd.__version__,'scipy':scipy.__version__,'matplotlib':matplotlib.__version__}
    for file in ['mag_aligned.csv', 'mag_aligned.json', 'meta.json', 'ina260.csv', 'rm3100.csv', 'mav/ATTITUDE.csv', 'mav/SERVO_OUTPUT_RAW.csv']:
        audit['input_sha256'][file] = sha(source / file)
    for label, raw in [('rm3100', raw_m), ('ina260', raw_i)]:
        dt = np.diff(raw.t_mono)
        audit[label] = {'rows': len(raw), 'rate_hz': float(1 / np.median(dt)),
                        'max_gap_ms': float(dt.max() * 1000), 'seq_gaps': int(np.sum(np.diff(raw.seq) != 1)),
                        'window_us_p99': float(raw.window_us.quantile(.99))}
    # Verify aligned INA polarity and averaging-centre correction against raw samples.
    it = raw_i.t_mono.to_numpy() - meta['ina260']['current_mid_before_ready_s']
    interp_i = np.interp(d.t_mono, it, -raw_i.current_a)
    audit['ina_alignment_max_error_a'] = float(np.max(abs(interp_i - d.ina_a)))
    err = interp_i - d.ina_a
    audit['ina_alignment_hover_rms_error_a'] = rms(err[d.t.between(20,80)])
    audit['ina_missing_aligned_samples'] = int(d.ina_a.isna().sum())
    # The exporter source is unavailable; retain its input and measure timing sensitivity.
    assert audit['ina_alignment_hover_rms_error_a'] < .1
    neg = raw_i[raw_i.current_a > 0].copy()
    neg['t_session_s'] = neg.t_mono - d.t_mono.iloc[0]
    neg['discharge_a'] = -neg.current_a
    neg.to_csv(out / 'negative_current_raw.csv', index=False)
    audit['negative_current'] = {'raw_samples': len(neg), 'min_discharge_a': float(-neg.current_a.max()),
        'first_s': float(neg.t_session_s.min()), 'last_s': float(neg.t_session_s.max())}
    audit['ina_seconds_above_15a'] = float(np.sum((-raw_i.current_a.to_numpy()[:-1]) > 15) * np.median(np.diff(raw_i.t_mono)))
    audit['armed_edges'] = d.loc[d.armed.diff().abs() > 0, ['t', 'armed']].to_dict('records')
    audit['lidar_at_or_above_179m_samples'] = int((d.lidar_m >= 179).sum())
    audit['lidar_nonphysical_over_5m_fraction_20_80'] = float((d.loc[d.t.between(20,80), 'lidar_m'] > 5).mean())
    timing = []
    for name, clock, divisor in [('ATTITUDE', 'time_boot_ms', 1000), ('SERVO_OUTPUT_RAW', 'time_usec', 1e6)]:
        m = pd.read_csv(source / 'mav' / f'{name}.csv')
        dt = np.diff(m[clock]) / divisor
        timing.append({'message': name, 'mean_source_rate_hz': float(1 / dt.mean()),
                       'max_source_gap_ms': float(dt.max() * 1000),
                       'max_receive_gap_ms': float(np.diff(m.t_mono).max() * 1000)})
    audit['mav_timing'] = timing
    # Interpolation only inside measured support. No low-rate lidar/GPS/compass features.
    t, g = prepare_grid(d)
    y = g[['bx_ut', 'by_ut']].to_numpy() * 1000
    x = g[FEATURES].to_numpy()
    yf, xf = bandpass(y), bandpass(x)
    hover = (t >= 20) & (t < 80)
    oof = {name: np.full_like(y, np.nan) for name in MODELS}
    rows, coefficients = [], []
    for k in range(5):
        a, b = 20 + k * 12, 32 + k * 12
        test = (t >= a) & (t < b)
        train = hover & ((t < a - 8) | (t >= b + 8))
        for name, cols in MODELS.items():
            intercept, coef, cond = fit(xf[train][:, cols], yf[train])
            prediction = intercept + xf[test][:, cols] @ coef
            oof[name][test] = prediction
            error = yf[test] - prediction
            rows.append({'fold': k, 'test_start_s': a, 'test_end_s': b, 'train_samples': int(train.sum()),
                         'model': name, 'rms_xy_nt': rms(error), 'rms_x_nt': rms(error[:,0]),
                         'rms_y_nt': rms(error[:,1]), 'condition_number_standardized': cond})
            for j, column in enumerate(cols):
                coefficients.append({'fold': k, 'model': name, 'feature': FEATURES[column],
                                     'x_nt_per_unit': coef[j,0], 'y_nt_per_unit': coef[j,1]})
    metrics = pd.DataFrame(rows)
    metrics.to_csv(out / 'blocked_cv.csv', index=False)
    pd.DataFrame(coefficients).to_csv(out / 'fold_coefficients.csv', index=False)
    summaries = {}
    for name in MODELS:
        residual = yf[hover] - oof[name][hover]
        summaries[name] = {'oof_rms_xy_nt': rms(residual), 'oof_rms_x_nt': rms(residual[:,0]),
                           'oof_rms_y_nt': rms(residual[:,1])}
    audit['raw_band_rms_xy_nt'] = rms(yf[hover])
    audit['model_comparison'] = summaries
    base = summaries['attitude']['oof_rms_xy_nt']
    for name in MODELS:
        summaries[name]['rms_improvement_vs_attitude_pct'] = 100 * (1 - summaries[name]['oof_rms_xy_nt'] / base)
    # Keep motion nuisance in the measurement; subtract electrical features only.
    exports = pd.DataFrame({'t': t, 'bx_resampled_ut': y[:,0]/1000, 'by_resampled_ut': y[:,1]/1000,
                            'bxy_resampled_ut': np.hypot(y[:,0],y[:,1])/1000,
                            'ina_a': g.ina_a, 'roll_rad':g.roll,'pitch_rad':g.pitch,'yaw_rad':g.yaw,
                            'in_evaluation_interval': hover.astype(int)})
    for name in MODELS:
        for j, axis in enumerate('xy'):
            exports[f'b{axis}_{name}_oof_diagnostic_residual_nt'] = (yf - oof[name])[:,j]
    fitted = {}
    for name, cols in MODELS.items():
        intercept, coef, cond = fit(xf[hover][:,cols], yf[hover])
        fitted[name] = {'features': [FEATURES[c] for c in cols], 'coefficients_nt_per_unit': coef.tolist(),
                        'intercept_nt': intercept.tolist(), 'condition_number_standardized': cond}
        if name == 'attitude': continue
        electrical = [j for j, c in enumerate(cols) if c >= 4]
        ec = [cols[j] for j in electrical]
        correction = xf[:,ec] @ coef[electrical]
        # Candidate export is limited to the identification interval and frequency band.
        correction[~hover] = np.nan
        for j, axis in enumerate('xy'):
            exports[f'b{axis}_{name}_candidate_ut'] = (y[:,j] - correction[:,j])/1000
            exports[f'b{axis}_{name}_electrical_band_nt'] = correction[:,j]
        exports[f'bxy_{name}_candidate_ut']=np.linalg.norm(y-correction,axis=1)/1000
    exports.to_csv(out / 'experimental_candidates_100hz.csv', index=False)
    (out / 'models.json').write_text(json.dumps({'status':'EXPERIMENTAL — no electrical model accepted for operational correction',
         'scope':'Flight 35, 20–80 s, 0.3–10 Hz only; no DC extrapolation', 'models':fitted}, indent=2))
    # Rate nuisance sensitivity: tests whether motor proxies merely track motion dynamics.
    rates = bandpass(g[['p','q','r']].to_numpy())
    z = np.c_[xf[:,:4], rates, xf[:,4:]]
    sensitivity = []
    for k in range(5):
        a,b=20+k*12,32+k*12
        te=(t>=a)&(t<b);tr=hover&((t<a-8)|(t>=b+8))
        for name, cols in [('attitude_rates',list(range(7))), ('attitude_rates_current',list(range(8))),
                           ('attitude_rates_current_pwm',list(range(11)))]:
            intercept,coef,cond=fit(z[tr][:,cols],yf[tr])
            sensitivity.append({'fold':k,'model':name,'rms_xy_nt':rms(yf[te]-intercept-z[te][:,cols]@coef)})
    pd.DataFrame(sensitivity).to_csv(out/'rate_sensitivity.csv',index=False)
    # Spectra retain each continuous interval; no concatenation of disjoint blocks.
    fig, ax = plt.subplots(4, 1, figsize=(12, 11), sharex=True, constrained_layout=True)
    ax[0].plot(d.t,d.bxy_ut,lw=.6); ax[0].set_ylabel('Measured Bxy (µT)')
    ax[1].plot(d.t,d.ina_a,lw=.6);ax[1].set_ylabel('Discharge (A)')
    for c in ['roll','pitch','yaw']:
        values=d[c]-(d.loc[d.t.between(20,80),c].mean() if c=='yaw' else 0)
        ax[2].plot(d.t,np.degrees(values),label=c if c!='yaw' else 'yaw − hover mean',lw=.6)
    ax[2].set_ylabel('Attitude / relative yaw (deg)');ax[2].legend(ncol=3)
    ax[3].plot(d.t,d.lidar_m.clip(upper=2),lw=.6);ax[3].set_ylabel('Lidar, clipped 2 m');ax[3].set_xlabel('Session time (s)')
    for a in ax: a.axvspan(20,80,color='green',alpha=.08); a.grid(alpha=.2)
    fig.suptitle('Flight 35 only — measured planar field, current, motion and suspect lidar')
    fig.savefig(out/'overview.png',dpi=150);plt.close(fig)
    fig,ax=plt.subplots(2,2,figsize=(12,8),constrained_layout=True)
    for j,axis in enumerate('xy'):
        ax[j,0].plot(t[hover],yf[hover,j],label='Measured band',lw=.6,alpha=.6)
        for name in ['attitude','attitude_current','attitude_current_pwm']:
            ax[j,0].plot(t[hover],(yf-oof[name])[hover,j],label=name,lw=.65)
        ax[j,0].set_ylabel(f'B{axis} residual (nT)');ax[j,0].set_xlabel('Session time (s)')
        for name in MODELS:
            # Plot fold spectra separately then average: avoid artificial boundary jumps.
            spectra=[]
            for k in range(5):
                m=(t>=20+12*k)&(t<32+12*k)
                f,power=signal.welch((yf-oof[name])[m,j],fs=FS,nperseg=512)
                spectra.append(power)
            ax[j,1].semilogy(f,np.mean(spectra,axis=0),label=name)
        ax[j,1].set_xlim(.3,15);ax[j,1].set_xlabel('Hz');ax[j,1].set_ylabel('Residual PSD (nT²/Hz)')
    ax[0,0].legend(fontsize=8);ax[0,1].legend(fontsize=8)
    for j in range(2): ax[j,1].set_ylim(1e-2,1e6)
    for a in ax.flat:a.grid(alpha=.2)
    fig.suptitle('Held-out predictions, 0.3–10 Hz — nuisance residuals are diagnostics, not corrected Earth field')
    fig.savefig(out/'validation.png',dpi=150);plt.close(fig)
    (out / 'audit.json').write_text(json.dumps(audit, indent=2))
    print(json.dumps({'comparison':summaries,'alignment_error_a':audit['ina_alignment_max_error_a'],
                      'negative_current':audit['negative_current'],'mav_timing':timing},indent=2))


def self_check():
    rng=np.random.default_rng(35)
    x=rng.normal(size=(200,4)); w=rng.normal(size=(4,2));b=np.array([3.,-2.])
    intercept,coef,_=fit(x,x@w+b)
    assert np.allclose(intercept,b) and np.allclose(coef,w)
    t=np.arange(6000)/FS
    sine=np.sin(2*np.pi*t)
    result=bandpass(sine)
    assert .95 < rms(result[1000:-1000])/rms(sine[1000:-1000]) < 1.05
    assert np.max(abs(np.array([[1,1,1],[-1,1,-1],[1,-1,-1],[-1,-1,1]]).sum(0)))==0
    # Correlated current and attitude must be fitted jointly; retain the motion term.
    attitude=rng.normal(size=1000)
    current=2*attitude+rng.normal(size=1000)
    target=(7*attitude+3*current)[:,None]
    intercept,coef,_=fit(np.c_[attitude,current],target)
    assert np.allclose(target[:,0]-current*coef[1,0],7*attitude)


if __name__ == '__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--source',type=Path,default=Path.home()/'Downloads/flight_0035')
    args=parser.parse_args()
    self_check()
    main(args.source)
