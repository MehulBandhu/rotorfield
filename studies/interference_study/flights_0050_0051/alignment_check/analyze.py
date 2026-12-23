"""Exploratory run-offset diagnostic; does not alter the frozen calibration or field data."""
from pathlib import Path
import json
import hashlib
import numpy as np
import pandas as pd
from pyproj import Geod
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.ticker import AutoMinorLocator

ROOT = Path(__file__).resolve().parent
STUDY = ROOT.parent
ROOT.mkdir(exist_ok=True)
source = STUDY / 'results/geometry_matched_profile_pairs.csv'
pairs = pd.read_csv(source)
# Fixed geometry split, no endpoint/IGRF fitting. Earlier reports already inspected these flights.
pairs['split'] = np.select([pairs.pressure50_m <= 15, pairs.pressure50_m >= 20],
                           ['Fit offset', 'Check offset'], default='Unused')
summary = []
for reference, g in pairs.groupby('reference'):
    fit = g[g.split == 'Fit offset']
    test = g[g.split == 'Check offset']
    assert len(fit) and len(test)
    assert not set(fit.time50_s) & set(test.time50_s)
    assert not set(fit.time_reference_s) & set(test.time_reference_s)
    for clock in ['time50_s', 'time_reference_s']:
        assert np.min(np.abs(fit[clock].to_numpy()[:,None] - test[clock].to_numpy()[None,:])) >= 5
    assert g.time50_s.is_unique and g.time_reference_s.is_unique
    assert g.separation_m.max() <= 3 and g.height_difference_m.max() <= .5
    offset = -float(fit.difference50_minus_reference_nt.median())
    idx = g.index
    pairs.loc[idx, 'added_offset_nt'] = offset
    pairs.loc[idx, 'aligned_difference_nt'] = g.difference50_minus_reference_nt + offset
    raw = test.difference50_minus_reference_nt.to_numpy()
    aligned = raw + offset
    summary.append(dict(reference=int(reference), fit_pairs=len(fit), check_pairs=len(test),
        added_offset_nt=offset, check_raw_rmse_nt=float(np.sqrt(np.mean(raw**2))),
        check_aligned_rmse_nt=float(np.sqrt(np.mean(aligned**2))),
        check_aligned_median_nt=float(np.median(aligned)),
        check_aligned_min_nt=float(aligned.min()), check_aligned_max_nt=float(aligned.max()),
        note='Different bins, not independent replicates; GPS/pressure co-location uncertain.'))
pd.DataFrame(summary).to_csv(ROOT / 'offset_check.csv', index=False)
pairs.to_csv(ROOT / 'pairs_with_alignment.csv', index=False)

extreme = pd.read_csv(STUDY / 'full_maps/results/extreme_windows.csv')
peaks = extreme[extreme.flight == 50].reset_index(drop=True)
native = pd.read_csv(STUDY / 'results/flight_50_calibrated_native.csv')
diagnostics = []
for peak in peaks.itertuples():
    a = native[native.t.between(peak.event_t_s - 1, peak.event_t_s + 1, inclusive='left')]
    yaw = np.deg2rad(a.yaw_deg.dropna())
    diagnostics.append(dict(label=peak.label, t_s=peak.event_t_s,
        pressure_mean_m=float(a.pressure_delta_m.mean()),
        field_mean_nt=float(a.field_nt.mean()), field_sd_nt=float(a.field_nt.std()),
        roll_mean_deg=float(a.roll_deg.mean()), pitch_mean_deg=float(a.pitch_deg.mean()),
        yaw_circular_mean_deg=float(np.rad2deg(np.arctan2(np.sin(yaw).mean(), np.cos(yaw).mean())) % 360),
        current_mean_a=float(a.discharge_a.mean()), current_sd_a=float(a.discharge_a.std()),
        gyro_rms_deg_s=float(np.sqrt(np.mean(a.gyro_norm_deg_s**2)))))
pd.DataFrame(diagnostics).to_csv(ROOT / 'peak_diagnostics.csv', index=False)
_, _, separation = Geod(ellps='WGS84').inv(peaks.longitude.iloc[0], peaks.latitude.iloc[0],
                                       peaks.longitude.iloc[1], peaks.latitude.iloc[1])
cal = pd.read_csv(STUDY / 'full_maps/results/extreme_calibration_comparison.csv')
contrast = cal[cal.flight == 50].pivot(index='method', columns='label', values='mean_nt')
contrast['far_minus_high_nt'] = contrast['Maximum horizontal radius'] - contrast['Maximum pressure altitude']
contrast.to_csv(ROOT / 'contrast_by_calibration.csv')
far = pd.read_csv(STUDY / 'full_maps/results/flight50_farthest_run_0p5s.csv')
outward, returning = far[far.direction == 'Outward'], far[far.direction == 'Return']
return_checks = []
geod = Geod(ellps='WGS84')
for a in outward.itertuples():
    for b in returning.itertuples():
        if abs(a.t-b.t) < 5 or abs(a.pressure_m-b.pressure_m) > .5:
            continue
        _, _, dxy = geod.inv(a.longitude,a.latitude,b.longitude,b.latitude)
        if dxy <= 3:
            return_checks.append(dict(outward_t_s=a.t,return_t_s=b.t,separation_m=dxy))
metadata = dict(purpose='Test a constant run offset; no absolute calibration or asymptote estimate.',
    fit='Median field difference for existing geometry-selected pairs at <=15 m pressure altitude.',
    check='Disjoint existing pairs at >=20 m; 15–20 m unused. Fit/check separated by >=5 s on each flight. No field-based pair selection.',
    paired_baseline='Unshifted and shifted differences evaluated on exactly the same check observations.',
    exploratory=True, previous_flights_already_inspected=True,
    source_sha256=hashlib.sha256(source.read_bytes()).hexdigest(),
    peak_window_xy_separation_m=float(separation),
    peak_window_vertical_separation_m=float(peaks.pressure_m.iloc[0]-peaks.pressure_m.iloc[1]),
    farthest_run_outward_return_checks=return_checks,
    return_check_gate='>=5 s apart, <=3 m reported XY separation, <=0.5 m pressure-height difference.',
    limitations=['Relative alignment only; cannot identify calibration, temporal variation or GPS/height mismatch.',
        'Adjacent seconds correlated; counts are not independent repeats; no formal accuracy/confidence interval.',
        'One high check pair for Flight 48 is weak evidence.',
        'No modification to original data, calibration parameters or field products.'])
(ROOT / 'METHOD.json').write_text(json.dumps(metadata, indent=2) + '\n')

plt.rcParams.update({'font.family':'sans-serif','font.sans-serif':['Helvetica','Arial','DejaVu Sans'],
    'font.size':9,'axes.labelsize':10,'axes.titlesize':10,'axes.linewidth':.8,
    'xtick.direction':'in','ytick.direction':'in','xtick.top':True,'ytick.right':True,'svg.fonttype':'none'})
fig, axes = plt.subplots(1, 2, figsize=(8.3, 3.8), sharex=True, sharey=True)
for ax, stat, color in zip(axes, summary, ['#0072B2', '#D55E00']):
    g = pairs[pairs.reference == stat['reference']]
    ax.axvspan(0,15,color='#eeeeee',zorder=0)
    ax.axvspan(20,30,color='#f1f5f7',zorder=0)
    ax.axhline(0,c='#333333',lw=.8)
    ax.scatter(g.pressure50_m,g.difference50_minus_reference_nt,s=27,facecolors='none',edgecolors='#888888',lw=.8)
    for split, marker in [('Fit offset','o'),('Check offset','^'),('Unused','x')]:
        s=g[g.split==split]
        ax.scatter(s.pressure50_m,s.aligned_difference_nt,s=35,c=color,marker=marker,lw=.9)
    ax.set_title(f"Flight 50 vs {stat['reference']}: add {stat['added_offset_nt']:.0f} nT",loc='left',pad=9)
    ax.set_xlabel('Flight 50 pressure altitude (m)')
    ax.set_xlim(0,30);ax.set_ylim(-260,115)
    ax.xaxis.set_minor_locator(AutoMinorLocator());ax.yaxis.set_minor_locator(AutoMinorLocator())
    ax.text(.04,.05,f"Higher-altitude check: n = {stat['check_pairs']}\nRMSE: {stat['check_raw_rmse_nt']:.0f} to {stat['check_aligned_rmse_nt']:.0f} nT",
            transform=ax.transAxes,fontsize=8,bbox=dict(facecolor='white',edgecolor='none',alpha=.9,pad=2))
axes[0].set_ylabel('Field difference: Flight 50 − reference (nT)')
handles=[Line2D([],[],marker='o',mfc='none',mec='#888888',ls='none',label='Original difference'),
         Line2D([],[],marker='o',color='#555555',ls='none',label='Aligned: fit ≤15 m'),
         Line2D([],[],marker='^',color='#555555',ls='none',label='Aligned: check ≥20 m'),
         Line2D([],[],marker='x',color='#555555',ls='none',label='15–20 m unused')]
fig.legend(handles=handles,loc='lower center',bbox_to_anchor=(.5,.005),ncol=2,frameon=False,fontsize=8)
fig.subplots_adjust(left=.105,right=.985,top=.89,bottom=.28,wspace=.12)
for ext in ['png','svg']:
    fig.savefig(ROOT / f'offset_check.{ext}',dpi=240,bbox_inches='tight',pad_inches=.12)
plt.close(fig)
print(json.dumps({'alignment':summary,'peak_geometry':metadata,'diagnostics':diagnostics},indent=2))
