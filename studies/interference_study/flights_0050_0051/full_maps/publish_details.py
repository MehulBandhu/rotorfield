"""Peaks, full observation maps and calibration limitations for review."""
from pathlib import Path
import hashlib,json,re,zipfile
import pandas as pd

ROOT=Path(__file__).resolve().parent;O=ROOT/'results';F=ROOT/'figures'
method=json.loads((ROOT/'METHOD.json').read_text());events=pd.read_csv(O/'extreme_windows.csv');runs=pd.read_csv(O/'flight50_major_excursions.csv')
sens=pd.read_csv(O/'calibration_sensitivity.csv');coverage=pd.read_csv(O/'coverage_and_scatter.csv')
def table(d,places=2):return d.to_html(index=False,border=0,float_format=lambda x:f'{x:,.{places}f}')
def fig(name,text):return f'<figure><a href="figures/{name}.svg"><img src="figures/{name}.png" alt="{name}"></a><figcaption>{text}</figcaption></figure>'
view=events[events.flight==50][['label','event_t_s','instant_pressure_m','instant_radius_m','instant_field_nt','mean_nt','sd_nt','pressure_p90_p10_m','lidar_valid_fraction']].copy()
view.columns=['Peak selected by','Time (s)','Pressure height (m)','GPS radius (m)','Instant field (nT)','Centred2s mean (nT)','Sample SD (nT)','2s height spread P90−P10 (m)','Valid lidar fraction']
parts=['''<!doctype html><html lang="en"><meta charset="utf-8"><meta name="viewport" content="width=device-width,initial-scale=1"><title>Full magnetic maps and Flight50 peaks</title>
<style>body{font:16px/1.6 Helvetica,Arial,sans-serif;max-width:1050px;margin:45px auto;padding:0 24px;color:#222}h1{font-size:27px}h2{font-size:21px;margin-top:35px}table{border-collapse:collapse;font-size:13px;display:block;overflow:auto}td,th{text-align:right;padding:7px 9px;border-bottom:1px solid #ccc}th{border-top:1px solid #333}figure{max-width:850px;margin:35px 0 45px}img{width:100%;height:auto}figcaption,small{font-size:13px;color:#444}a{color:#0072b2}code{font-size:13px}</style><body>
<h1>Full observations, calibration checks and Flight50’s farthest run</h1><p>5 December2026 · frozen Flight47-only ellipsoid + static TL · no recalibration or per-flight magnetic offset.</p>
<p><b>The calibration is not independently certified.</b> The completed47-only and38+47 corrections differ mainly by20–30nT on these flights, and fullTL usually changes the result by less than25nT relative to staticTL. They do not remove the much larger changing signal near the terrace. Shared gain/model bias can remain even when methods agree; local magnetic gradients, sensor/boom motion and remaining aircraft effects are not separated here.</p>
<p>All native recorded paired measurements enter non-overlapping0.5s scalar means. All564powered-flight bins in50 and188in51 have mapped GPS positions. No quiet-only, magnetic-flatness or magnetic-outlier selection is used for these full maps. Whole-recording views include ground/transition samples; a few initial bins lack GPS and remain in the exported CSV.</p>
<p><a href="review_bundle.zip">Review bundle</a> · <a href="results/flight50_all_recorded_0p5s.csv">Flight50 full half-second values</a> · <a href="results/flight51_all_recorded_0p5s.csv">Flight51 full half-second values</a> · <a href="../report.html">Earlier screened comparison</a></p>
<h2>Field at maximum height and horizontal distance</h2>''',table(view),
'<p>Flight50 reaches33.40m of standard-atmosphere pressure-altitude change at198.54s. The centred2s field average is41,698.0nT with22.8nT sampleSD. Lidar is invalid throughout that window near its35m slant-range limit. Pressure height varies by0.38m (P90−P10) and currentSD is0.85A, so this is a descriptive high-altitude value, not a passing quiet-hover measurement or absolute-error interval.</p>',
'<p>The largest reported horizontal radius is25.97m at312.80s, at8.26m pressure altitude. Instant field is42,199.9nT; the centred2s mean is42,159.2nT with80.5nT SD. The window has gyroRMS54.6°/s, currentSD2.12A and0.72m pressure-height spread. It is a moving turn and must not be called a stable ambient field estimate. GPS-antenna/origin uncertainties of order metres also limit the precision of the reported radius.</p>',
'<h2>Only the farthest reported horizontal run</h2>',
table(runs[['run_id','run_start_s','run_end_s','max_radius_m','peak_pressure_m','mean_nt','sd_nt']]),
'<p>Major excursions were identified by geometry alone: connected low-height portions beyond12m whose peak radius exceeds15m. Each run extends to the surrounding8m-radius crossings plus2s context. Run3 contains the global largest reported radius and spans roughly301–329s. Earlier excursions are not pooled into its plot. The0.9m difference between the second and third peak radii is smaller than GPS/origin uncertainty, so this ranking is only the receiver-reported ranking.</p>',
fig('flight50_farthest_run_radius','Farthest run only:0.5s scalar means with±within-bin SD, outward and return shown separately. The lower panel retains pressure height. The outward portion climbs from roughly5.2m to8.3m; the return reaches roughly12m. Different field values at the same radius are not a controlled horizontal-only comparison.'),
'<p>The first2s of this plotted run average about40,792nT at6.2m GPS radius and5.24m pressure height. Near the farthest turn, the field averages42,159nT: an apparent rise of about1,367nT (1.37µT). This is a contrast in the measured signal, not an independently isolated interference amplitude. Altitude, horizontal location, heading, motion and environmental effects change together. Earlier run2 averages42,133nT near its own farthest point, but its height, position and dynamics differ.</p>',
fig('flight50_farthest_run_time','Field, pressure height and GPS radius for exactly the same run. The dashed line marks the receiver-reported maximum radius. No field-based interval selection or mean alignment.'),
fig('flight50_farthest_run_gps','Measured path of the farthest run, with separate outward/return marker shapes. Colour is actual half-second mean field. Positions are GPS-antenna locations in the first-takeoff-facing frame.'),
'<h2>Full2D maps: mean field above, variability below</h2>',
'<p>These maps show all valid powered observations, including choppy portions. Their lower panels are within-half-second sampleSD on a logarithmic colour scale. SD includes genuine field change along a moving path and instrument variation; it is not a map of absolute magnetic error. No independent true-field reference exists from which to construct that error map. A2D view collapses different heights and repeat passes; the3D views retain height or field as a separate axis. Whole-record views additionally retain ground, low-power and transition bins. The calibration was learned in powered47manoeuvres, so its transfer to motors-off states is not independently validated; those bins are context, not a certified ground-field reference.</p>']
for n in [50,51]:
    parts.append(fig(f'flight{n}_field_variability_airborne',f'Flight{n}, all powered-flight observations averaged over0.5s. Mean field on top; within-window variability below. Equal horizontal scale, top toward initial front as estimated from FC yaw. No contour interpolation across unmeasured areas.'))
    parts.append(f'<p><a href="figures/flight{n}_field_variability_whole_recording.png">Flight{n}: whole recording including ground and transitions</a></p>')
parts+=['<h2>Recorded3D views</h2><p>The trajectory view uses pressure altitude in metres; the magnetic-field view uses field in nT as its vertical axis. Lines connect only consecutive observed bins, with gaps retained. They are measured tracks, not reconstructed continuous surfaces or surveyed building geometry. Rotatable views in the conversation allow flight, vertical axis and whole-record scope selection.</p>']
for n in [50,51]:
    parts.append(fig(f'flight{n}_3d_trajectory',f'Flight{n}: local GPS coordinates and pressure-height trajectory, coloured by actual mean magnetic field. The grey footprint is a plan projection, not a surveyed ground surface.'))
    parts.append(fig(f'flight{n}_3d_field_track',f'Flight{n}: same observed locations, raised by magnetic field instead of flight height. Vertical units are nT; no area between tracks is inferred.'))
parts+=['<h2>What the calibration and scatter checks show</h2>',table(sens),
'<p>These statistics compare five previously frozen methods on identical native samples. Powered-flightSD includes real motion/height/location variation and is not an accuracy metric. The47-only ellipsoid and47-only ellipsoid+staticTL differ by only about3nT over these target directions. The older38ellipsoid alone is offset by roughly326–361nT relative to the primary completed correction; it is not interchangeable with38+TL47. Agreement between completed corrections cannot exclude shared static-calibration, gain or environmental bias.</p>',table(coverage),
'<p>Median within0.5s SD is25.8nT in50 and43.1nT in51. Removing only a fitted linear time trend inside each half-second window gives median residual scatter22.9nT and23.7nT. The field means shown on maps are not detrended. This separates short-term residual scatter from slower within-window change; it neither establishes that the removed trend is geology nor supplies a total error bound. Correlated residuals, GPS uncertainty, height error, boom flex and absolute/model bias remain.</p>',
'<p>Directional proximity to the original47fitting samples is exported as a diagnostic. It is not a calibrated confidence score or proof of transfer. A reliable absolute check would require an independently verified scalar reference at matched sensor position, height and time, plus held-out repeat/heading tests in a sufficiently uniform external field. IGRF or sparse regional survey totals are not used to force the measured means.</p>',
'<h2>Verification and reproducibility</h2><p>The primary model and existing native source files are hash-checked unchanged. Native means are preserved by count-weighted half-second averaging. The interactive view’s flight switch, whole-record scope, vertical axis, selected-point details and narrow-width data flow pass an offline JavaScript check. Local-file browser preview was blocked by browser security policy, so its browser/WebGL rendering was not visually verified. Static figures were rendered and inspected. No alternate browser loading was attempted.</p>',
'<p><a href="METHOD.json">Definitions and source hashes</a> · <a href="results/extreme_windows.csv">All50/51extreme windows</a> · <a href="results/extreme_calibration_comparison.csv">Calibration values at extremes</a> · <a href="results/flight50_major_excursions.csv">Excursion values</a> · <a href="results/calibration_sensitivity.csv">Method sensitivity</a> · <a href="results/coverage_and_scatter.csv">Coverage/scatter</a> · <a href="results/verification.json">Verification record</a></p></body></html>']
report='\n'.join(parts)
for n in [47,48,49,50,51]:report=report.replace(f'Flight{n}',f'Flight {n}')
(ROOT/'index.html').write_text(report)
model=ROOT.parents[1]/'flights_0048_0049/tl47_only_on48/results/frozen_47_only_models.json'
assert hashlib.sha256(model.read_bytes()).hexdigest()==method['model_sha256']
assert all(hashlib.sha256(Path(p).read_bytes()).hexdigest()==h for p,h in method['source_hashes'].items())
verify={'model_sha256':method['model_sha256'],'new_fitting':False,'all_native_pairs_binned':True,
    'peak_windows':'2s centred on telemetry maxima, not magnetic extrema','variance':'Within-bin SD and separately detrended residual scatter; neither absolute error nor SEM.',
    'interactive':'Offline data-flow tests passed; browser preview blocked by URL security policy. Browser/WebGL rendering not visually verified.',
    'static_figures':'Rendered and inspected; no field interpolation or magnetic outlier rejection.'}
(O/'verification.json').write_text(json.dumps(verify,indent=2))
for link in re.findall(r'(?:href|src)="([^"]+)"',report):
    if not link.startswith('https://') and link!='review_bundle.zip':assert (ROOT/link).is_file(),link
files=[ROOT/x for x in ['index.html','METHOD.json','analyze_details.py','plot_details.py','publish_details.py','interactive-template.html','build_inline.py','check_inline.cjs']]
files+=list(O.glob('*'))+list(F.glob('*'))
with zipfile.ZipFile(ROOT/'review_bundle.zip','w',zipfile.ZIP_DEFLATED) as z:
    for path in files:
        if path.is_file():z.write(path,path.relative_to(ROOT))
    z.write(model,'frozen47_model.json')
with zipfile.ZipFile(ROOT/'review_bundle.zip') as z:assert z.testzip() is None
project=next(p for p in ROOT.parents if (p/'INDEX.html').exists());index=project/'INDEX.html';markup=index.read_text()
link='interference_study/flights_0050_0051/full_maps/index.html'
if link not in markup:
    marker='<section><h2>Flights50–51: height, horizontal travel and GPS</h2>';assert marker in markup
    index.write_text(markup.replace(marker,marker+f'<p><a href="{link}">Full0.5s field/variability maps,3D tracks, peak-height/radius readings and the farthest run</a></p>',1))
print('Published peak/whole-track report, calibration sensitivity and review bundle; no source or calibration changes.')
