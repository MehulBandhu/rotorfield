"""Plot physical tracks and stopping errors from the abstract experiment."""
import csv

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import numpy as np

from simulate import CASES, HOME_TOLERANCE, METHODS, OUT, RADIUS, TRIALS, mapped_field


COLORS = ('#536476', '#126d77', '#a75b25', '#943b6a')


def load_runs():
    runs = {}
    with (OUT/'comparison.csv').open() as handle:
        result_rows = list(csv.DictReader(handle))
    for i, case in enumerate(CASES):
        for j, method in enumerate(METHODS):
            with np.load(OUT/f'run_{i}_{j}.npz') as data:
                run = dict(data.items())
            row = result_rows[2*i+j]
            assert (row['field'], row['method']) == (case, method)
            finished = run['actual'][run['stop_time'].clip(max=len(run['actual'])-1), np.arange(TRIALS)]
            distances = np.linalg.norm(finished-np.array([RADIUS, 0]), axis=1)
            np.testing.assert_allclose(distances, run['miss'])
            expected = run['stopped'] & (distances <= HOME_TOLERANCE) & (run['turns'] >= .975)
            assert int(expected.sum()) == int(row['successful'])
            assert int((~run['stopped']).sum()) == int(row['timeouts'])
            np.testing.assert_allclose(np.median(distances), float(row['median_final_miss']))
            np.testing.assert_allclose(np.percentile(distances, 90), float(row['p90_final_miss']))
            runs[i, j] = run
    for i in range(1, len(CASES)):
        np.testing.assert_array_equal(runs[i, 0]['actual'], runs[0, 0]['actual'])
    return runs


def plot_paths(runs):
    fig, axes = plt.subplots(1, 3, figsize=(13, 5))
    t = np.linspace(0., 2*np.pi, 250)
    axis = np.linspace(-14., 14., 181)
    xy = np.stack(np.meshgrid(axis, axis), axis=-1)
    trial = 0  # Fixed before inspecting the runs.
    for i, (case, panel) in enumerate(zip(CASES, axes)):
        panel.contourf(axis, axis, mapped_field(xy, case), levels=np.linspace(-2.3, 2.3, 17),
                       cmap='coolwarm', alpha=.40, extend='both')
        panel.plot(RADIUS*np.cos(t), RADIUS*np.sin(t), color='white', ls='--', lw=1.5, label='Planned loop')
        panel.add_patch(plt.Circle((RADIUS, 0), HOME_TOLERANCE, fill=False, ec='#252c34', linestyle=':'))
        panel.plot(RADIUS, 0, marker='*', color='#252c34', ms=11, zorder=7, label='Launch and home')
        for j, (method, color) in enumerate(zip(METHODS, COLORS)):
            run = runs[i, j]
            finish = run['stop_time'][trial]
            track = run['actual'][:finish+1, trial]
            panel.plot(*track.T, lw=2., color=color, label=method)
            panel.plot(*track[-1], 'o', color=color, mec='white', mew=1., ms=8, zorder=6)
        panel.set_title(case, loc='left', fontsize=12, fontweight='bold')
        panel.set(xlim=(-14, 14), ylim=(-14, 14), xticks=[-10, 0, 10], yticks=[-10, 0, 10], aspect='equal')
        panel.spines[['top', 'right', 'left', 'bottom']].set_visible(False)
        panel.tick_params(length=0)
    fig.suptitle('Where the simulated vehicle actually went', x=.068, y=.98, ha='left', fontsize=19, fontweight='bold')
    fig.text(.068, .89, 'Same trial in all panels. Filled circles mark the stop or time limit. Axes use abstract distance units.', fontsize=10)
    handles, labels = axes[0].get_legend_handles_labels()
    fig.legend(handles, labels, loc='lower left', bbox_to_anchor=(.06, .025), ncols=4, frameon=False)
    fig.subplots_adjust(left=.07, right=.97, bottom=.16, top=.81, wspace=.14)
    fig.savefig(OUT/'paths.png', dpi=165)
    plt.close(fig)


def plot_distribution(runs):
    fig, panel = plt.subplots(figsize=(9.5, 5.1))
    series = [('Plan only', 0, 0, COLORS[0])]
    series += [(case+' with matching', i, 1, color) for i, (case, color) in enumerate(zip(CASES, COLORS[1:]))]
    for name, i, j, color in series:
        miss = np.sort(runs[i, j]['miss'])
        panel.step(np.r_[0., miss, 30.], np.r_[0., np.arange(1, TRIALS+1)/TRIALS*100, 100.],
                   label=name, where='post', lw=2.3, color=color)
    panel.axvline(HOME_TOLERANCE, color='#333a42', lw=1., ls=':')
    panel.annotate('Home tolerance', (HOME_TOLERANCE, 99), xytext=(6, -4), textcoords='offset points',
                   fontsize=9, va='top', color='#333a42')
    panel.grid(alpha=.24)
    panel.set(xlim=(0, 30), ylim=(0, 104), xlabel='Physical distance from launch at stop or time limit (abstract units)',
              ylabel='Share of trials (%)', yticks=[0, 25, 50, 75, 100])
    panel.spines[['right', 'top']].set_visible(False)
    panel.legend(loc='lower right', frameon=False)
    fig.suptitle('A wrong map can make some returns worse', x=.105, y=.965, ha='left', fontsize=18, fontweight='bold')
    fig.text(.105, .895, '160 paired trials per case. A completed loop is also required to count as a successful return.', fontsize=10)
    fig.subplots_adjust(left=.105, right=.97, bottom=.14, top=.82)
    fig.savefig(OUT/'return_errors.png', dpi=165)
    plt.close(fig)


if __name__ == '__main__':
    results = load_runs()
    plot_paths(results)
    plot_distribution(results)
