"""Abstract loop experiment. Positions, field strength and time use toy units."""
import csv
from pathlib import Path

import numpy as np


OUT = Path(__file__).resolve().parent
RADIUS = 10.
LENGTH = 2*np.pi*RADIUS
PACE = .30
TRIALS = 160
PARTICLES = 256
STEPS = 360
SEED = 65102
CASES = ('Distinct field', 'Repeated patterns', 'Map mismatch')
METHODS = ('Plan only', 'Plan + readings')
HOME_TOLERANCE = 1.5


def position(progress, lateral):
    angle = progress/RADIUS
    r = RADIUS+lateral
    return np.stack((r*np.cos(angle), r*np.sin(angle)), axis=-1)


def mapped_field(xy, case):
    x, y = np.moveaxis(xy, -1, 0)
    if case == 'Repeated patterns':
        angle = np.arctan2(y, x)
        return np.cos(4*angle)+.16*np.sin(8*angle)
    return .85*np.sin(.47*x+.18*y)+.8*np.cos(.12*x-.55*y)+.55*np.sin(.65*x+.51*y+.7)


def physical_field(xy, case, phase):
    field = mapped_field(xy, case)
    if case == 'Map mismatch':
        x, y = np.moveaxis(xy, -1, 0)
        field += .58*np.sin(.30*x-.21*y+phase)
    return field


def run(case, method, truth_inputs):
    pace_error, side_error, offset, phase, motion_noise, sensor_noise = truth_inputs
    rng = np.random.default_rng(SEED+1)
    progress = np.zeros(TRIALS)
    lateral = np.zeros(TRIALS)
    stopped = np.zeros(TRIALS, dtype=bool)
    stop_time = np.full(TRIALS, STEPS)
    actual_history, estimate_history = [], []
    shape = (TRIALS, PARTICLES)
    s = np.zeros(shape)
    d = s.copy()
    pace = rng.normal(0., .055, shape)
    side = rng.normal(0., .035, shape)
    offset_mean = np.zeros(shape)
    offset_variance = .9**2
    log_weight = np.full(shape, -np.log(PARTICLES))
    estimate_s = progress.copy()
    estimate_d = lateral.copy()
    action = np.zeros(TRIALS)
    stops_within = np.zeros(TRIALS, dtype=bool)
    robot_home = np.array([RADIUS, 0.])
    for t in range(STEPS+1):
        moving = ~stopped
        if t:
            progress[moving] += np.maximum(.04, PACE+pace_error[moving]+motion_noise[t, moving, 0])
            lateral[moving] = .985*lateral[moving]+side_error[moving]+action[moving]+motion_noise[t, moving, 1]
        actual = position(progress, lateral)
        if method == 'Plan + readings':
            if t:
                s += np.maximum(.04, PACE+pace+rng.normal(0., .025, shape))
                d = .985*d+side+action[:, None]+rng.normal(0., .052, shape)
                pace = .998*pace+rng.normal(0., .004, shape)
                side = .998*side+rng.normal(0., .003, shape)
            observed = physical_field(actual, case, phase) + offset + sensor_noise[t]
            predicted = mapped_field(position(s, d), case)+offset_mean
            variance = .23**2+offset_variance
            residual = observed[:, None]-predicted
            log_weight -= .5*residual**2/variance
            log_weight -= np.max(log_weight, axis=1, keepdims=True)
            weight = np.exp(log_weight)
            weight /= weight.sum(axis=1, keepdims=True)
            offset_mean += offset_variance/variance*residual
            offset_variance *= .23**2/variance
            estimate_s[moving] = np.sum(weight*s, axis=1)[moving]
            estimate_d[moving] = np.sum(weight*d, axis=1)[moving]
            for i in np.flatnonzero(moving & (np.sum(weight**2, axis=1) > 2/PARTICLES)):
                cdf = np.cumsum(weight[i]); cdf[-1] = 1.
                parent = np.searchsorted(cdf, (np.arange(PARTICLES)+rng.random())/PARTICLES)
                for values in (s, d, pace, side, offset_mean):
                    values[i] = values[i, parent]
                log_weight[i] = -np.log(PARTICLES)
        else:
            estimate_s[moving] = t*PACE
        estimate = position(estimate_s, estimate_d)
        just_stopped = moving & (estimate_s >= LENGTH)
        stop_time[just_stopped] = t
        miss = np.linalg.norm(actual-robot_home, axis=1)
        stops_within[just_stopped] = (progress[just_stopped] >= .975*LENGTH) & (miss[just_stopped] <= HOME_TOLERANCE)
        stopped |= just_stopped
        actual_history.append(actual)
        estimate_history.append(estimate)
        action = -np.clip(.10*estimate_d, -.15, .15)
        if stopped.all():
            break
    return dict(actual=np.stack(actual_history), estimated=np.stack(estimate_history),
                miss=miss, stop_time=stop_time, stopped=stopped, success=stops_within,
                turns=progress/LENGTH)


def make_truth_inputs():
    rng = np.random.default_rng(SEED)
    return (rng.uniform(-.07, .07, TRIALS), rng.uniform(-.049, .049, TRIALS),
            rng.normal(0., .9, TRIALS), rng.uniform(-np.pi, np.pi, TRIALS),
            rng.normal(0., [.023, .047], (STEPS+1, TRIALS, 2)), rng.normal(0., .23, (STEPS+1, TRIALS)))


def main():
    inputs = make_truth_inputs()
    rows = []
    for case_index, case in enumerate(CASES):
        for method_index, method in enumerate(METHODS):
            result = run(case, method, inputs)
            assert ((result['miss'] <= HOME_TOLERANCE) & (result['turns'] >= .975) & result['stopped'] == result['success']).all()
            np.savez_compressed(OUT/f'run_{case_index}_{method_index}.npz', **result)
            rows.append(dict(field=case, method=method, trials=TRIALS, successful=int(result['success'].sum()),
                             timeouts=int((~result['stopped']).sum()), median_final_miss=float(np.median(result['miss'])),
                             p90_final_miss=float(np.percentile(result['miss'], 90))))
            print(rows[-1], flush=True)
    with (OUT/'comparison.csv').open('w') as handle:
        writer = csv.DictWriter(handle, fieldnames=rows[0])
        writer.writeheader()
        writer.writerows(rows)


if __name__ == '__main__':
    main()
