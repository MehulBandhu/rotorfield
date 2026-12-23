"""Paired survey-magnetometry replay and a scheduled instrument calibration check."""
import argparse
import csv
import json
from pathlib import Path

import numpy as np
from pyproj import Transformer
import rasterio
from rasterio.windows import Window
from scipy.ndimage import map_coordinates
from scipy.signal import lfilter

HERE = Path(__file__).resolve().parent
GRID = HERE.parents[1] / 'exports/GSI_Matching_Demo_2026-12-04/data/gsi/TAIL_TMI_GE.tiff'
DT = 0.1
TIME = np.arange(0, 100, DT)
HEIGHTS = (80, 120, 160)
MAIN = 42000.0
# Synthetic post-installation interference coefficients in nT (rate in rad/s).
COEF = np.array([1.5, 3.4, -2.8, 2.0, 1.7, -1.3, 3.2, 4.5, 1.4])
PROBES = (0, .25, .5, 1., 2., 5.)
METHODS = ('raw', 'compensated')
SPLITS = ('threshold', 'evaluation')


def read_maps(path):
    east, north = Transformer.from_crs(4326, 32643, always_xy=True).transform(76.770023, 13.772638)
    with rasterio.open(path) as src:
        assert src.crs.to_epsg() == 32643 and src.res == (37.5, 37.5)
        row, col = src.index(east, north)
        window = Window(col-64, row-64, 129, 129)
        plane = src.read(1, window=window, masked=True)
        if np.ma.getmaskarray(plane).any() or not np.isfinite(plane).all():
            raise ValueError('Incomplete survey window.')
        transform = src.window_transform(window)
    padded = np.pad(plane.astype(float), 64, mode='reflect')
    k = 2*np.pi*np.fft.fftfreq(len(padded), 37.5)
    radial_k = np.hypot(k[:, None], k[None, :])
    spectrum = np.fft.fft2(padded)
    maps = {h: np.fft.ifft2(spectrum*np.exp(-(h-80)*radial_k)).real[64:-64, 64:-64] for h in HEIGHTS}
    assert np.allclose(maps[80], plane)
    # Positions are relative to the centre of last night's GSI tile.
    row0, col0 = (north-transform.f)/transform.e-.5, (east-transform.c)/transform.a-.5
    return maps, (row0, col0)


def sample(plane, origin, xy):
    rc = np.stack((origin[0]-xy[1]/37.5, origin[1]+xy[0]/37.5))
    if rc.min() < 0 or rc.max() > len(plane)-1:
        raise ValueError('Path outside the valid field window.')
    return map_coordinates(plane, rc, order=1, prefilter=False)


def colored(rng, seconds, sigma):
    a = np.exp(-DT/seconds)
    drive = rng.normal(0, sigma*np.sqrt(1-a*a), TIME.size)
    return lfilter([1], [1, -a], drive, zi=[a*rng.normal(0, sigma)])[0]


def platform_terms(yaw, roll, pitch, load):
    # ENU coordinates, body axes forward/left/up. Synthetic ambient dip 25 deg northward.
    h, v = np.cos(np.deg2rad(25)), -np.sin(np.deg2rad(25))
    forward = h*np.sin(yaw)*np.cos(pitch) + v*np.sin(pitch)
    left = h*np.cos(yaw)
    up = v*np.cos(pitch) - h*np.sin(yaw)*np.sin(pitch)
    left, up = left*np.cos(roll)+up*np.sin(roll), -left*np.sin(roll)+up*np.cos(roll)
    # Dominant permanent, induced, rate and load terms. This is a reduced scalar model.
    rate = np.gradient(np.unwrap(yaw), DT)
    return np.column_stack((np.ones_like(yaw), forward, left, up, forward*left,
                            forward*up, rate, load, load*forward))


def instruments(rng, yaw, roll, pitch, load):
    imu = [angle + np.deg2rad(rng.normal(0, .15) + colored(rng, .8, .12))
           for angle in (yaw, roll, pitch)]
    measured_load = load + rng.normal(0, .015, TIME.size)
    return platform_terms(*imu, measured_load)


def calibration():
    # Independent uniform-field sorties with an external reference field and wider attitude coverage.
    rng = np.random.default_rng(60501)
    design, observation = [], []
    for flight in range(12):
        p = rng.uniform(0, 2*np.pi, 4)
        yaw = p[0] + (-1)**flight*TIME*(2*np.pi/80) + .09*np.sin(TIME/3+p[1])
        roll = .24*np.sin(TIME/3.1+p[2])
        pitch = .16*np.sin(TIME/4.2+p[3])
        load = .38*np.sin(TIME/7+p[0]) + .12*np.cos(TIME/1.8+p[2])
        design.append(instruments(rng, yaw, roll, pitch, load))
        observation.append(platform_terms(yaw, roll, pitch, load) @ COEF + colored(rng, 2, .4)
                           + rng.normal(0, .12, TIME.size))
    return np.linalg.lstsq(np.vstack(design), np.concatenate(observation), rcond=None)[0]


def survey_line(rng):
    p = rng.uniform(0, 2*np.pi, 6)
    heading = p[0]
    tangent = np.array([np.cos(heading), np.sin(heading)])[:, None]
    normal = np.array([-np.sin(heading), np.cos(heading)])[:, None]
    offset = rng.uniform(-185, 185, (2, 1))
    speed = rng.uniform(22, 25)
    s = (TIME-50)*speed
    cross = 74*np.sin(s/325+p[1]) + 25*np.sin(s/162+p[2])
    planned = offset + tangent*s + normal*cross
    advance = rng.uniform(-19, 19)*np.sin(TIME/19+p[3])
    sideways = rng.uniform(-25, 25)*np.sin(TIME/16+p[4])
    true = planned + tangent*advance + normal*sideways
    velocity = np.gradient(true, DT, axis=1)
    course = np.unwrap(np.arctan2(velocity[1], velocity[0]))
    yaw = course + rng.uniform(-.055,.055) + .012*np.sin(TIME/8+p[2])
    roll = np.arctan2(np.linalg.norm(velocity, axis=0)*np.gradient(course, DT), 9.81)
    pitch = .035 + .026*np.sin(TIME/8+p[3])
    load = .25*np.sin(TIME/11+p[0])+.13*np.cos(TIME/2.8+p[4]) + .45*np.abs(roll)
    # The field is sampled at the boom tip. Both paths include the nominal forward lever.
    arm = 1.5*np.stack((np.cos(yaw), np.sin(yaw)))*np.cos(pitch)
    east_speed, north_speed = np.gradient(planned, DT, axis=1)
    nominal_course = np.arctan2(north_speed, east_speed)
    return (planned+1.5*np.stack((np.cos(nominal_course), np.sin(nominal_course))),
            true+arm, yaw, roll, pitch, load)


def local_contrast(residual, tick):
    # One scheduled one-second field check. Each equally long adjacent off-window has half weight.
    return residual[tick:tick+10].mean() - .5*(residual[tick-10:tick].mean()
                                               + residual[tick+10:tick+20].mean())


def simulate_pass(rng, maps, origin, fitted):
    planned, true, yaw, roll, pitch, load = survey_line(rng)
    # A new spatial discrepancy realization per trial, shared by paired heights and arms.
    # Random Fourier approximation to a 20 nT RMS squared-exponential field of 127 m length.
    wave = rng.normal(0, 1/127, (24, 2))
    phase = rng.uniform(0, 2*np.pi, (24, 1))
    modes = 20*np.sqrt(2/len(wave))*np.cos(wave @ true + phase)
    wavenumbers = np.linalg.norm(wave, axis=1)
    tick = int(rng.integers(120, 870))
    transfer = COEF + rng.normal(0, [.3,.45,.45,.3,.25,.25,.4,.55,.25])
    drift = np.cumsum(rng.normal(0, .034*np.sqrt(DT), TIME.size))
    platform = platform_terms(yaw, roll, pitch, load) @ transfer
    noise = colored(rng, .65, .32) + rng.normal(0, .12, TIME.size) + drift
    raw_error = platform + noise
    corrected_error = raw_error - instruments(rng, yaw, roll, pitch, load) @ fitted
    # Sensitivity only: additional post-compensation correlated interference in a noisier installation.
    extra_noise = colored(rng, .65, 3.)
    result = {}
    for height, plane in maps.items():
        expected = MAIN + sample(plane, origin, planned)
        at_position = MAIN + sample(plane, origin, true)
        discrepancy = np.exp(-(height-80)*wavenumbers) @ modes
        physical = at_position + discrepancy
        raw = physical + raw_error
        corrected = physical + corrected_error
        rows = {}
        for name, reading in zip(METHODS, (raw, corrected)):
            residual = reading-expected
            rows[name] = dict(
                sensor_rmse=float(np.sqrt(np.mean((reading-physical)**2))),
                plan_rmse=float(np.sqrt(np.mean(residual**2))),
                exact_xy_map_rmse=float(np.sqrt(np.mean((reading-at_position)**2))),
                route_only_rmse=float(np.sqrt(np.mean((at_position-expected)**2))),
                map_peak_to_peak=float(np.ptp(expected)),
                check_nt=float(local_contrast(residual, tick)),
                noisy_check_nt=float(local_contrast(residual+extra_noise, tick)),
            )
        result[height] = rows
        if height == 120:
            trace = np.column_stack((TIME, planned.T, true.T, np.rad2deg(yaw), np.rad2deg(roll),
                                     np.rad2deg(pitch), load, expected, at_position, physical, raw, corrected,
                                     np.where((np.arange(len(TIME))>=tick)&(np.arange(len(TIME))<tick+10),2.,0.)))
            assert np.isclose(local_contrast(trace[:,-1], tick), 2)
    return result, trace


def interval(k, n):
    p, z = k/n, 1.95996398454
    den = 1+z*z/n
    mid = (p+z*z/(2*n))/den
    radius = z*np.sqrt(p*(1-p)/n+z*z/(4*n*n))/den
    return [float(max(mid-radius,0)), float(min(mid+radius,1))]


def write_csv(dest, rows):
    with dest.open('w', newline='') as f:
        out = csv.DictWriter(f, fieldnames=list(rows[0]))
        out.writeheader()
        out.writerows(rows)


def figures(trace, rows, stress_rows, path):
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    with plt.rc_context({'font.size':10,'axes.spines.top':False,'axes.spines.right':False,
                         'axes.labelcolor':'#374151','text.color':'#182735','axes.titleweight':'bold',
                         'figure.facecolor':'white','axes.facecolor':'white'}):
        fig = plt.figure(figsize=(10.5,7.5), layout='constrained')
        gs=fig.add_gridspec(3,2,height_ratios=[1.25,1,1])
        field=fig.add_subplot(gs[0,:])
        t=trace[:,0]
        field.plot(t, trace[:,9]-MAIN, color='#547c9a',lw=1.6, label='Map along the flight plan')
        field.plot(t, trace[:,13]-MAIN, color='#bd5733',lw=1.4, label='Compensated reading')
        field.set(title='A survey pass over the GSI anomaly at 120 m',ylabel='Field relative to 42 µT (nT)',
                  xlabel='Time (s)',xlim=(0,100))
        field.legend(frameon=False,ncol=2,fontsize=9)
        errors=fig.add_subplot(gs[1,:])
        for i,color,label in [(12,'#b15c42','Raw'),(13,'#087d75','Compensated')]:
            errors.plot(t, trace[:,i]-trace[:,11], color=color,lw=1.1,label=label)
        errors.axhline(0,color='#74828a',lw=.65)
        errors.set(xlabel='Time (s)',ylabel='Error (nT)',title='Same samples, measured against the simulated field at the boom',xlim=(0,100))
        errors.legend(frameon=False,ncol=2,fontsize=9)
        zoom=fig.add_subplot(gs[2,0])
        indices=np.flatnonzero(trace[:,-1])
        around=(t>=t[indices[0]]-2)&(t<=t[indices[-1]]+2)
        base=trace[:,13]-trace[:,9]
        zoom.plot(t[around],base[around],color='#5e7182',label='Check off')
        zoom.plot(t[around],(base+trace[:,-1])[around],color='#087d75',label='2 nT applied')
        zoom.set(title='One scheduled instrument check',ylabel='Reading − plan (nT)',xlabel='Time (s)')
        zoom.legend(frameon=False,fontsize=8)
        power=fig.add_subplot(gs[2,1])
        for data, label, color in [(rows, 'Nominal boom', '#087d75'),
                                   (stress_rows, 'Extra 3 nT RMS', '#b15c42')]:
            rr=[r for r in data if r['height_m']==120 and r['method']=='compensated']
            power.plot([r['check_nt'] for r in rr],[r['rate']*100 for r in rr],marker='o',ms=4,
                       color=color,label=label)
        power.set(title='Scheduled checks across held-out passes',xlabel='Applied field step (nT)',ylabel='Check passed (%)',
                  ylim=(-4,104))
        power.legend(frameon=False,fontsize=8)
        for ax in fig.axes:
            ax.grid(axis='y',alpha=.16)
        fig.savefig(path,dpi=165)
        plt.close(fig)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--grid', type=Path, default=GRID)
    parser.add_argument('--out', type=Path, default=HERE)
    args = parser.parse_args()
    args.out.mkdir(parents=True, exist_ok=True)
    maps, origin = read_maps(args.grid)
    fitted = calibration()
    samples, powers, metrics, stress = [], [], [], []
    for split_id, split in enumerate(SPLITS):
        for trial in range(800):
            result, trace = simulate_pass(np.random.default_rng([60502, split_id, trial]), maps, origin, fitted)
            if split == 'evaluation' and trial == 0:
                example = trace
            for h in HEIGHTS:
                for method in METHODS:
                    samples.append(dict(split=split,trial=trial,height_m=h,method=method,**result[h][method]))
    for h in HEIGHTS:
        for method in METHODS:
            runs = [r for r in samples if r['height_m']==h and r['method']==method]
            test = [r for r in runs if r['split']=='evaluation']
            for key, target in [('check_nt', powers), ('noisy_check_nt', stress)]:
                train = [r[key] for r in runs if r['split']=='threshold']
                threshold = float(np.quantile(train, .95, method='higher'))
                contrasts = np.array([r[key] for r in test])
                # An additive field step shifts this linear scheduled contrast by exactly its amplitude.
                for amp in PROBES:
                    k = int(np.sum(contrasts+amp > threshold))
                    low, high = interval(k, len(test))
                    target.append(dict(height_m=h, method=method,check_nt=amp, threshold_nt=threshold,
                                       successes=k,passes=len(test),rate=k/len(test),low95=low,high95=high))
            metrics.append(dict(height_m=h,method=method,passes=len(test),
                                **{key:float(np.median([r[key] for r in test])) for key in
                                   ('sensor_rmse','plan_rmse','exact_xy_map_rmse','route_only_rmse','map_peak_to_peak')}))
    write_csv(args.out/'summary.csv',metrics)
    write_csv(args.out/'scheduled_checks.csv',powers)
    write_csv(args.out/'noise_stress.csv',stress)
    write_csv(args.out/'pass_metrics.csv',samples)
    np.savetxt(args.out/'example_trace.csv',example, fmt='%.7f', delimiter=',', comments='',
               header='seconds,plan_e_m,plan_n_m,true_e_m,true_n_m,yaw_deg,roll_deg,pitch_deg,load_proxy,plan_map_nt,true_xy_map_nt,physical_field_nt,raw_nt,compensated_nt,scheduled_step_nt')
    figures(example,powers,stress,args.out/'survey_trace.png')
    print(json.dumps(metrics, indent=2))


if __name__ == '__main__':
    main()
