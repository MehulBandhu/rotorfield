"""Pressure-derived altitude and separately labelled FC estimate; no magnetic fitting."""
from pathlib import Path
import json
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.ticker import AutoMinorLocator

ROOT = Path(__file__).resolve().parent
OUT = ROOT / 'results'
FIG = ROOT / 'figures'
plt.rcParams.update({'font.family': 'sans-serif', 'font.sans-serif': ['Helvetica', 'Arial', 'DejaVu Sans'],
    'font.size': 9, 'axes.titlesize': 10, 'axes.labelsize': 10, 'axes.linewidth': .8,
    'xtick.direction': 'in', 'ytick.direction': 'in', 'xtick.top': True, 'ytick.right': True, 'svg.fonttype': 'none'})
def pressure_altitude(p):
    # NWS pressure-altitude relation, hPa to metres; atmospheric model, not surveyed height.
    return 145366.45 * .3048 * (1 - (np.asarray(p) / 1013.25) ** .190284)

assert pressure_altitude(1013.25) == 0
assert pressure_altitude(900) > pressure_altitude(910)
rows = []
for n, colour in [(48, '#0072B2'), (49, '#D55E00')]:
    d = pd.read_csv(OUT / f'flight_{n}_native.csv')
    summary = json.loads((OUT / f'flight_{n}_summary.json').read_text())
    raw = pd.read_csv(ROOT / f'input/flight_{n:04d}/mav/SCALED_PRESSURE.csv')
    raw = raw[(raw.src_sys == 1) & (raw.src_comp == 1)].copy()
    raw = raw.sort_values('time_boot_ms').drop_duplicates('time_boot_ms')
    assert raw.press_abs.between(500, 1100).all()
    clock = summary['clock']
    origin = float((d.t_mono - d.t).median())
    np.testing.assert_allclose(d.t_mono - d.t, origin, atol=1e-9)
    fc = raw.time_boot_ms / 1000
    raw['t'] = fc + clock['offset_pi_minus_fc_s'] + clock['relative_clock_slope_ppm'] * 1e-6 * (fc - clock['reference_fc_s']) - origin
    lo, hi = summary['airborne_span_s']
    ground = d[d.t.between(lo - 15, lo - 5, inclusive='left') & (d.armed == 0) & (d.discharge_a < 2)]
    assert len(ground) > 100 and ground.t.diff().max() < .1
    ref = raw[raw.t.between(ground.t.min(), ground.t.max())]
    assert len(ref) > 100
    p0 = float(ref.press_abs.median())
    raw['pressure_relative_m'] = pressure_altitude(raw.press_abs) - pressure_altitude(p0)
    assert abs(float(raw.loc[ref.index, 'pressure_relative_m'].median())) < .02
    fc_zero = float(ground.baro_relative_m.median())
    raw.to_csv(OUT / f'flight_{n}_pressure_altitude.csv', index=False)
    airborne = raw[raw.t.between(lo, hi)]
    peak = airborne.loc[airborne.pressure_relative_m.idxmax()]
    post = raw[(raw.t > d.t.max() - 10) & (raw.t <= d.t.max())]
    rows.append(dict(flight=n, reference_start_s=float(ref.t.min()), reference_end_s=float(ref.t.max()),
        reference_pressure_hpa=p0, pressure_altitude_peak_m=float(peak.pressure_relative_m), peak_time_s=float(peak.t),
        postrecord_last10s_pressure_height_m=float(post.pressure_relative_m.median()),
        fc_relative_zero_m=fc_zero, max_pressure_packet_gap_s=float(raw.t.diff().max())))
    fig, ax = plt.subplots(figsize=(7.4, 3.5))
    # Break gaps rather than drawing a fictitious interpolated pressure history.
    y = raw.pressure_relative_m.copy()
    y[raw.t.diff() > .15] = np.nan
    ax.plot(raw.t, y, c=colour, lw=.65, label='Pressure-derived altitude (standard atmosphere)')
    ax.plot(d.t, d.baro_relative_m - fc_zero, c='#777777', ls='--', lw=.75, label='Flight-controller fused estimate')
    ax.axhline(0, c='#bbbbbb', lw=.6, zorder=0)
    ax.axvspan(lo, hi, color='#aaaaaa', alpha=.08, lw=0)
    ax.set_title(f'Flight {n}: barometric altitude over time', loc='left', pad=10)
    ax.set_xlabel('Time from recording start (s)')
    ax.set_ylabel('Altitude change from preflight (m)')
    ax.set_xlim(0, d.t.max())
    ax.xaxis.set_minor_locator(AutoMinorLocator())
    ax.yaxis.set_minor_locator(AutoMinorLocator())
    ax.legend(frameon=False, fontsize=7.5, loc='best')
    fig.tight_layout(pad=1)
    for ext in ['png', 'svg']:
        fig.savefig(FIG / f'flight_{n}_barometric_altitude.{ext}', dpi=220)
    plt.close(fig)

pd.DataFrame(rows).to_csv(OUT / 'barometric_altitude_summary.csv', index=False)
(OUT / 'barometric_method.json').write_text(json.dumps({
    'input': 'SCALED_PRESSURE.press_abs, hPa; time_boot_ms mapped using the existing affine TIMESYNC fit.',
    'formula_m': '0.3048 * 145366.45 * (1 - (p_hpa/1013.25)^0.190284)',
    'source': 'https://www.weather.gov/media/epz/wxcalc/pressureAltitude.pdf',
    'zero': 'Median pressure during the preflight 15-to-5-second window before the inferred flight span, restricted to unarmed and discharge<2 A. No later re-zeroing or drift removal.',
    'meaning': 'Change in standard-atmosphere pressure altitude; true geometric height depends on air temperature, pressure drift, flow effects and sensor errors. Sensor temperature is not assumed to be ambient air temperature.',
    'correction_to_prior_labels': 'The inherited baro_relative_m column is GLOBAL_POSITION_INT.relative_alt/1000, a fused FC estimate. It is not a direct raw barometer channel. Old main field/height plots have been relabelled without changing magnetic results.',
    'rows': rows}, indent=2))
print(pd.DataFrame(rows).round(3).to_string(index=False))
