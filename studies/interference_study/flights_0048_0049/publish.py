"""Publish the two independent checks without changing calibration or window selection."""
from pathlib import Path
import hashlib, html, json, zipfile
import pandas as pd

ROOT = Path(__file__).resolve().parent
O = ROOT / 'results'
previous = ROOT.parent / 'flights_0044_0047'
s = pd.read_csv(O / 'summary.csv')
w = pd.read_csv(O / 'selected_high_windows.csv')
pair = json.loads((O / 'high_window_comparison.json').read_text())
inventory = json.loads((ROOT / 'inventory.json').read_text())
assert not json.loads((O / 'assessment.json').read_text())['fit_performed_on48_or49']
assert w.set_index('flight').loc[49, 'passes_relaxed']
assert not w.set_index('flight').loc[48, 'passes_relaxed']
assert not w.passes_strict_hover.any()

main = w[['flight', 'start_s', 'end_s', 'height_m', 'mean_nt', 'sd_nt']].copy()
main.columns = ['Flight', 'Start (s)', 'End (s)', 'Median clearance (m)', 'TL total (nT)', 'Sample SD (nT)']
main['Screen'] = ['Failed: yaw and GPS speed', 'Relaxed pass; strict fail']
sensitivity = w[['flight', 'field38_mean_nt', 'mean_nt', 'ellipsoid47_mean_nt', 'conditional_cal_low_nt', 'conditional_cal_high_nt']].copy()
sensitivity.columns = ['Flight', '38 ellipsoid (nT)', '38 + TL47 (nT)', '47 ellipsoid (nT)', 'Conditional source spread: lower', 'Conditional source spread: upper']
gps = w[['flight', 'latitude', 'longitude', 'gps_hacc_m', 'gps_speed_m_s']].copy()
gps.columns = ['Flight', 'Latitude', 'Longitude', 'Reported horizontal accuracy (m)', 'Median speed (m/s)']
def table(d, places=2):
    return d.to_html(index=False, border=0, float_format=lambda x: f'{x:,.{places}f}')
def figure(stem, caption):
    return f'<figure><a href="figures/{stem}.svg"><img src="figures/{stem}.png" alt="{html.escape(caption)}"></a><figcaption>{caption}</figcaption></figure>'

parts = ['''<!doctype html><html lang="en"><meta charset="utf-8"><meta name="viewport" content="width=device-width,initial-scale=1">
<title>Flights 48 and 49 — higher terrace flights</title><style>
body{font:16px/1.6 Helvetica,Arial,sans-serif;max-width:1000px;margin:45px auto;padding:0 24px;color:#222}
h1{font-size:27px}h2{font-size:21px;margin-top:35px}a{color:#0072b2}
table{border-collapse:collapse;font-size:13px;display:block;overflow:auto}th,td{text-align:right;padding:7px 9px;border-bottom:1px solid #ccc}th{border-top:1px solid #333}
figure{margin:32px 0 40px;max-width:880px}img{width:100%;height:auto}figcaption,small{font-size:13px;color:#444}code{font-size:13px}
</style><body><h1>Flights 48 and 49: higher terrace flights</h1>
<p>3 December 2026 · unchanged sensors, mounting, battery and wiring confirmed by the flight operator.</p>
<p><b>The two recordings show a repeatable rise in total field with terrace clearance, becoming less steep higher up.</b>
Flight 48 reaches 23.99 m and Flight 49 reaches 28.88 m by projected lidar. The highest qualifying relaxed window is Flight 49, 70–72 s: <b>41,685 nT at 28.76 m</b>, with 21 nT native sample SD. Neither recording contains a strict quiet hover. A clean-building clearance and the absolute Earth field have not been established.</p>
<p>Applied unchanged: Flight 38 static ellipsoid followed by the frozen eight-term static residual TL47 correction.
No coefficients, offsets, gates or field levels were fitted to Flights 48 or 49. The selected correction is our existing best transfer candidate, with provisional absolute calibration.</p>
<p><a href="review_bundle.zip">Review bundle</a> · <a href="results/selected_high_windows.csv">High-window results</a> · <a href="results/all_window_checks.csv">Every eligible 2 s window</a> · <a href="PROTOCOL.json">Protocol</a></p>
<h2>Barometric altitude over time</h2>
<p>The earlier dashed trace was labelled too loosely as barometric: it is GLOBAL_POSITION_INT.relative_alt, the flight controller's fused estimate. The separate pressure-derived curves below use SCALED_PRESSURE.press_abs and a standard-atmosphere pressure-altitude conversion, zeroed once during an unarmed preflight interval. Peak pressure-altitude changes are 23.79 m and 27.54 m. These are not surveyed geometric heights.</p>''']
if (ROOT / 'historical_comparison/index.html').exists():
    parts.append('<p><a href="historical_comparison/index.html">Compare with Flights 37, 39 and 41–43 using the same frozen correction</a></p>')
if (ROOT / 'tl47_only_on48/index.html').exists():
    parts.append('<p><a href="tl47_only_on48/index.html">New test: fit calibration on Flight47 alone, without Flight38, then apply to Flight48</a></p>')
for n in [48, 49]:
    parts.append(figure(f'flight_{n}_barometric_altitude',
        f'Flight {n}: logged pressure converted to standard-atmosphere altitude change; grey dashed line is the separately zeroed fused FC altitude. '
        'Shading denotes the inferred flight span. Full recording, no drift removal, and pressure gaps are left open. '
        'Temperature, weather and flow effects limit geometric-height accuracy.'))
parts.append('<p><a href="results/barometric_altitude_summary.csv">Pressure-altitude summary</a> · <a href="results/barometric_method.json">Conversion and reference intervals</a>. '
    'Formula: <a href="https://www.weather.gov/media/epz/wxcalc/pressureAltitude.pdf">National Weather Service pressure-altitude relation</a>.</p><h2>Field and clearance over time</h2>')
for n in [48, 49]:
    parts.append(figure(f'flight_{n}_field_and_clearance',
        f'Flight {n}. Grey: native corrected scalar samples; colour: disjoint 1 s scalar means; black: disjoint 5 s scalar means. '
        'Lower panel: projected lidar clearance and separately zeroed flight-controller fused altitude. The shaded 2 s window is the high interval reported below. '
        + ('It fails the hover screen.' if n == 48 else 'It passes the relaxed screen only.')))
parts += ['<h2>Highest screened intervals</h2>', table(main),
    '<p>Flight 48 has no high passing window. Its 106–108 s interval is the above-15 m window closest to the unchanged telemetry limits: yaw SD 3.39° exceeds 3°, and median GPS speed 0.386 m/s exceeds 0.35 m/s. Its height spread is 0.195 m, just below the 0.20 m limit. It must not be presented as a qualified quiet hover.</p>',
    '<p>Flight 49 passes the relaxed limits at 70–72 s: gyro RMS 7.42°/s, yaw SD 0.56°, current SD 0.748 A, height P90−P10 0.116 m, and median GPS speed 0.117 m/s. Its current and height variation exceed the stricter thresholds. Both intervals contain 91 disjoint native SET/RESET pairs. Window selection uses telemetry and height, never magnetic flatness.</p>',
    figure('flight_49_high_window', 'Flight 49 high interval, all native corrected points. Dashed line: mean. Shading: ±1 sample SD; neither a confidence interval for the mean nor an absolute error bound.'),
    '<p><a href="figures/flight_48_high_window.png">Flight 48 high-interval close-up (screen failed)</a></p>',
    '<h2>Does the field settle with height?</h2>',
    figure('field_vs_clearance', 'All complete 1 s bins during the inferred flight spans; these include climbs and descents. Lines connect fixed height-band means and are descriptive, not a fitted physical building model. Open squares mark relaxed-screen passes; most points are not quiet hovers.'),
    '<p>The similar curves in two new flights support a real, repeatable height-related effect. The increase is already present with the Flight 38 ellipsoid alone, so the TL47 residual correction did not create the whole trend. A local environmental gradient, including the building, is a plausible cause. Residual aircraft effects correlated with height, attitude or power have not been independently separated.</p>',
    '<p>Flight 49 still changes by about 66 nT between its 20–25 m and 25–30 m bands (different sampled times and heights). The two selected high windows differ by 21.2 nT over 5.01 m of clearance, but Flight 48 fails its screen and their reported GPS positions differ by 1.46 m. These are not controlled same-position measurements or a pure vertical-gradient estimate. The curves becoming flatter does not prove that the building contribution has reached zero.</p>',
    '<p>For context only, applying this same fixed model to Flight 43 at 72–74 s gives 40,941.6 nT at 6.03 m, versus 41,685.4 nT in the new Flight 49 high window. Different flights, positions and conditions prevent assigning the entire difference to height.</p>',
    '<h2>Calibration sensitivity and uncertainty</h2>', table(sensitivity),
    '<p>The three methods were frozen previously; this table does not reselect the winner on new data. At the Flight 49 high window, keeping only the Flight 38 ellipsoid gives 42,076.5 nT, while adding TL47 gives 41,685.4 nT: a 391 nT shift. The separately fitted powered Flight 47 ellipsoid gives 41,723.4 nT. Model dependence remains much larger than the 21 nT within-window scatter.</p>',
    '<p>The conditional source spread uses the union of 2.5–97.5 percentile ranges from 80 six-second and 80 twelve-second moving-block refits of Flight 47. The Flight 38 baseline, TL model, ridge penalty and reference gauge are held fixed. These ranges describe source-coefficient sensitivity only; they exclude static-baseline bias, environmental/model error and uncertainty in the absolute field. Correlated readings are not counted as independent samples to produce an artificially small standard error.</p>',
    '<p>All Flight 49 high-window field directions lie within 5° of at least one original source47 fitting direction; Flight 48 has about 65% within 5°. This checks local directional proximity, not that the calibration is physically valid or globally well constrained. Flight 38 was a props-off terrace calibration at roughly 2 m: field nonuniformity along the moving boom could have entered it. Uniform ambient field offset alone would not invalidate an ellipsoid fit, but that uniformity was not demonstrated.</p>',
    '<h2>GPS context and reference fields</h2>', table(gps, 7),
    figure('gps_shared_frame', 'One common origin and rotation: Flight 48 takeoff front is up, the observer is behind it. The Flight 49 track keeps its GPS offset rather than being independently recentered. Selected interval: cross = failed, dot = relaxed pass. Dashed circles show receiver-reported horizontal accuracy, not a surveyed confidence boundary.'),
    '<p>The selected coordinates are within a few metres of earlier terrace flights. Metre-scale GPS uncertainty, building multipath and the uncorrected GPS-antenna-to-magnetometer lever arm prevent exact co-location claims.</p>',
    '<p>IGRF14 at the Flight 49 coordinates, FC UTC and GPS ellipsoidal height is 41,827.7 nT. The TL result is 142.2 nT below this smooth global reference; the Flight 38-only result is 248.8 nT above it. IGRF is not the local total field and was not used to force a correction. The nearest available Bangalore/Rural survey point is about 1.79 km away, with its attached residual anomaly +416.7 nT. Sparse sampling, different heights/epochs and missing station metadata mean that this point cannot validate or invalidate either absolute reading. No map-derived offset or extrapolation was applied. <a href="results/nearest_survey_points.csv">Nearest-point details</a>.</p>',
    '<h2>How to validate calibration at a location</h2>',
    '<p>A calibration should remove sensor and aircraft effects while preserving genuine spatial field changes. A smooth time series or agreement with IGRF alone cannot establish that. Keep coefficients frozen and use new observations at known sensor positions and heights. Repeat measurements with different headings and normal powered conditions, checking whether residual field still follows orientation or current. A 60 cm boom moves the sensor through a circle during yaw, so turning the aircraft in place does not hold the magnetometer at one position; gradients along that circle must be small or measured.</p>',
    '<p>Repeat survey-line crossings at matched sensor height and compare the readings after accounting for time variation with a stationary reference. Report bias and the distribution of repeat/cross-over differences at the same bandwidth. Independent scalar measurements at matched position, height and time are needed to check absolute intensity; the reference instrument and position mismatch also have uncertainty. A PPM can supply that reference if its performance is verified. Spatially separated readings require a measured gradient before comparison.</p>',
    '<p>These tests follow the use of heading checks, cross-over differences and absolute-reference adjustment described by <a href="https://doi.org/10.1029/2021GC009745">Kaub et al. (2021)</a>. Flights 48 and 49 give encouraging repeatability of the height profile, but do not yet supply an independent absolute-reference validation.</p>',
    '<h2>Data integrity and reproduction</h2>',
    '<p>Available ADC sequences, alternating SET/RESET polarity, 18-bit bounds and exact disjoint-pair reconstruction passed checks. The affine clock-fit P90 residuals are 0.620 ms and 0.592 ms. The lidar and zeroed FC estimate are broadly consistent, but neither provides a surveyed roof datum. The inherited baro_relative_m column is the fused FC relative altitude, not raw barometric altitude; likewise, the legacy lidar_minus_launch_baro summary keys compare lidar with that FC estimate. Both archive metadata files mark recording closure incomplete: the available data are continuous, while unrecorded tails are unknown. Logging began less than the configured 120 s warmup target before the powered flight; no thermal accuracy claim is made.</p>',
    '<p>Field correction is applied to every native paired vector, followed by the scalar norm and TL residual. Averaging acts on those scalar results. Complete-bin weighted means are checked against the underlying native samples; no vector smoothing before magnitude, height-based field removal, per-flight mean alignment, new-flight calibration or survey fitting was used.</p>',
    '<p>Heights are projected lidar clearances to the surface viewed, assuming level ground and body-down mounting, not street-level AGL. No four-floor height offset was invented. The inferred powered flight spans are 37–213 s and 39–121 s, not an independent landing/takeoff annotation.</p>',
    '<p><a href="README.txt">Methods and reproduction</a> · <a href="results/assessment.json">Full assessment</a> · <a href="results/verification.json">Verification record</a> · <a href="inventory.json">Archive hashes</a> · <a href="results/flight_48_calibrated_native.csv">Flight 48 native data</a> · <a href="results/flight_49_calibrated_native.csv">Flight 49 native data</a></p></body></html>']
(ROOT / 'report.html').write_text('\n'.join(parts))
# Include the maintained README in the export without rewriting it.

checks = []
for item in inventory:
    original = Path(item['archive'])
    digest = hashlib.sha256(original.read_bytes()).hexdigest()
    assert digest == item['sha256']
    checks.append({'flight': item['flight'], 'archive_sha256_unchanged': digest})
verification = {'source_model_sha256': json.loads((O / 'assessment.json').read_text())['frozen_model_sha256'],
    'new_flight_fit': False, 'assertions': ['ADC continuity, polarity and bounds', 'exact disjoint reconstruction',
    'frozen model matches previous package', 'native-scalar bin mean preservation', 'original hover thresholds', 'all plots rendered and inspected'],
    'archives': checks,
    'pressure_altitude_checks': ['SCALED_PRESSURE hPa bounds', 'NWS conversion zero and monotonicity',
        'TIMESYNC mapping reuses frozen affine clock fit', 'unarmed low-current preflight reference',
        'reference pressure gives zero relative pressure altitude', 'packet gaps left open',
        'fused FC altitude relabelled separately; no magnetic outputs changed']}
(O / 'verification.json').write_text(json.dumps(verification, indent=2))

project = next(p for p in ROOT.parents if (p / 'INDEX.html').exists())
index = project / 'INDEX.html'
markup = index.read_text()
if 'flights_0048_0049/report.html' not in markup:
    marker = '<section><h2>Flights 44–47</h2>'
    assert marker in markup
    new = '<section><h2>Flights 48–49: higher terrace flights</h2><p><a href="interference_study/flights_0048_0049/report.html">Frozen TL47, field versus terrace clearance, high-window detail and GPS</a> · <a href="interference_study/flights_0048_0049/review_bundle.zip">Review bundle</a></p><p>Independent checks, no refitting. Maximum projected clearances 24 and 29 m; Flight49 has one relaxed high window at 41,685 nT with 21 nT sample SD. No strict quiet hover or verified building-clean height.</p></section>\n'
    index.write_text(markup.replace(marker, new + marker, 1))
if (ROOT / 'historical_comparison/index.html').exists():
    markup = index.read_text()
    if 'flights_0048_0049/historical_comparison/index.html' not in markup:
        marker = '<section><h2>Flights 48–49: higher terrace flights</h2>'
        assert marker in markup
        index.write_text(markup.replace(marker, marker + '<p><a href="interference_study/flights_0048_0049/historical_comparison/index.html">Compare Flights 37, 39, 41–43 and 48–49: one calibration, field versus height and hover checks</a></p>', 1))
if (ROOT / 'tl47_only_on48/index.html').exists():
    markup = index.read_text()
    if 'flights_0048_0049/tl47_only_on48/index.html' not in markup:
        marker = '<section><h2>Flights 48–49: higher terrace flights</h2>'
        assert marker in markup
        index.write_text(markup.replace(marker, marker + '<p><a href="interference_study/flights_0048_0049/tl47_only_on48/index.html">Flight47-only calibration on48: static and full TL, without Flight38</a></p>', 1))

stems = ['flight_48_barometric_altitude', 'flight_49_barometric_altitude', 'flight_48_field_and_clearance', 'flight_49_field_and_clearance', 'flight_48_high_window',
         'flight_49_high_window', 'field_vs_clearance', 'gps_shared_frame']
exports = [ROOT / x for x in ['report.html', 'README.txt', 'PROTOCOL.json', 'inventory.json', 'user_context.json', 'process_raw.py', 'analyze_frozen.py', 'plot_barometric.py', 'publish.py']]
exports += list(O.glob('*'))
exports += [ROOT / 'figures' / f'{stem}.{ext}' for stem in stems for ext in ['png', 'svg']]
with zipfile.ZipFile(ROOT / 'review_bundle.zip', 'w', zipfile.ZIP_DEFLATED) as z:
    for path in sorted(exports):
        if path.is_file(): z.write(path, path.relative_to(ROOT))
    for name in ['calibration_package.json', 'flight47_frozen_models.json', 'flight47_calibration_assessment.json', 'flight47_selected_bootstrap.npz']:
        z.write(previous / 'results' / name, f'frozen_source47/{name}')
    for study in ['historical_comparison', 'tl47_only_on48']:
        childzip = ROOT / study / 'review_bundle.zip'
        if childzip.exists():
            with zipfile.ZipFile(childzip) as child:
                for name in child.namelist():
                    z.writestr(study + '/' + name, child.read(name))
            z.write(childzip, study + '/review_bundle.zip')
with zipfile.ZipFile(ROOT / 'review_bundle.zip') as z:
    assert z.testzip() is None
print('Published report, verified archive hashes, source snapshots and review bundle. Project index updated.')
