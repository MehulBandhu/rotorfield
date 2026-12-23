"""Reviewable flight results, with the failed clean-point assumption kept explicit."""
from pathlib import Path
import hashlib,json,re,zipfile
import pandas as pd

ROOT=Path(__file__).resolve().parent;O=ROOT/'results';F=ROOT/'figures'
a=json.loads((O/'assessment.json').read_text());summary=pd.read_csv(O/'summary.csv');q=pd.read_csv(O/'flight51_screened_gps_values.csv')
rad=pd.read_csv(O/'flight50_horizontal_radius_bins.csv');pairs=pd.read_csv(O/'geometry_matched_profile_pairs.csv')
def table(d,places=2):return d.to_html(index=False,border=0,float_format=lambda x:f'{x:,.{places}f}')
def figure(stem,caption):return f'<figure><a href="figures/{stem}.svg"><img src="figures/{stem}.png" alt="{stem}"></a><figcaption>{caption}</figcaption></figure>'
high=[]
for n,lo in [(49,70),(50,70),(50,226)]:
    w=pd.read_csv(O/f'flight_{n}_window_checks.csv');r=w[w.start_s==lo].iloc[0]
    high.append(dict(Flight=n,Interval=f'{int(r.start_s)}–{int(r.end_s)} s',Pressure_height_m=r.pressure_m,Lidar_clearance_m=r.lidar_m,Mean_nT=r.mean_nt,Sample_SD_nT=r.sd_nt))
points=q[['point_id','start_s','end_s','latitude','longitude','pressure_m','lidar_m','mean_nt','sd_nt','change_between_1s_halves_nt','map_tier','gps_path_diameter_m','hacc_m']].copy()
points.columns=['ID','Start (s)','End (s)','Latitude','Longitude','Pressure height (m)','Lidar (m)','Mean (nT)','Sample SD (nT)','Second half − first half (nT)','Motion tier','GPS path diameter (m)','Reported hacc (m)']
pairsummary=pairs.groupby('reference').agg(pairs=('difference50_minus_reference_nt','size'),median_difference_nt=('difference50_minus_reference_nt','median'),median_separation_m=('separation_m','median'),median_height_difference_m=('height_difference_m','median')).reset_index()
view=summary[summary.flight.isin([50,51])][['flight','max_pressure_delta_m','max_projected_lidar_m','max_reported_horizontal_radius_m','strict_hover_windows','relaxed_hover_windows']].copy()
view.columns=['Flight','Max pressure altitude (m)','Max projected lidar (m)','Max GPS radius (m)','Strict hover windows','Relaxed hover windows']
parts=['''<!doctype html><html lang="en"><meta charset="utf-8"><meta name="viewport" content="width=device-width,initial-scale=1"><title>Flights50–51: height, horizontal travel and GPS measurements</title>
<style>body{font:16px/1.6 Helvetica,Arial,sans-serif;max-width:1050px;margin:45px auto;padding:0 24px;color:#222}h1{font-size:27px}h2{font-size:21px;margin-top:35px}table{border-collapse:collapse;font-size:13px;display:block;overflow:auto}td,th{text-align:right;padding:7px 9px;border-bottom:1px solid #ccc}th{border-top:1px solid #333}figure{max-width:900px;margin:35px 0 45px}img{width:100%;height:auto}figcaption,small{font-size:13px;color:#444}a{color:#0072b2}code{font-size:13px}</style><body>
<h1>Flights 50 and 51</h1><p>5 December 2026 · sensors, boom, battery and wiring unchanged; same house terrace, confirmed by the flight operator. Reference Flights48–49 were recorded3December and explicitly confirmed as the desired comparison pair.</p>
<p><b>Flight50 shows both height dependence and a strong horizontal dependence.</b> Its pressure-altitude change reaches33.4m, while lidar approaches its35m limit. At9–10m pressure altitude, descriptive radial-bin means rise by about866nT from7.4m to24.0m from takeoff. Near-launch profiles sit below the previous recordings; the second, farther vertical column differs from the first.</p>
<p><b>Flight51 does not establish a clean stationary magnetic map.</b> Three2s intervals pass the declared motion-based map screens, but their native sampleSD is191–354nT and their first/second-second means change by317–623nT. Their GPS locations and descriptive averages are exported with these limits; no interpolated field surface or validated point truth is produced.</p>
<p>Every flight is recalculated with the same frozen <b>Flight47-only ellipsoid + eight-term static TL</b>. No50/51 calibration fit, per-flight magnetic mean shift, altitude correction or map alignment was applied. Existing38+47 remains a sensitivity check, not the displayed primary calibration.</p>
<p><a href="review_bundle.zip">Figures, data and reproduction bundle</a> · <a href="results/flight51_screened_gps_values.csv">Flight51 GPS values and variability</a> · <a href="results/flight51_screened_values.geojson">GeoJSON</a> · <a href="PROTOCOL.json">Protocol</a></p>''',table(view),
'<h2>Flight50: field versus vertical height</h2>',
figure('flight50_height_comparison_48_49','Complete1s scalar means passing the declared reduced-motion/current/GPS screen; climbs and descents are allowed. Pressure altitude is zeroed once before each recording. The50near-launch and farther GPS-radius groups are kept separate. Earlier48/49observations are shown across their measured roughly0–6m takeoff radii. These clouds are not spatially registered vertical columns or quiet-only field estimates.'),
'<p>Near launch in50, the5–10m pressure-height band averages41,087.6nT at8.84m, and the25–30m band41,587.4nT at27.64m: an apparent increase of about500nT. This is descriptive scaling over the selected samples, not a fitted inverse-power building model or a pure vertical gradient. The farther column averages41,686.7nT across seven qualifying1s bins in the30–35m band; no strict quiet hover validates the maximum-height field.</p>',
table(pd.DataFrame(high)),
'<p>The comparable high relaxed windows in49 and50 differ by−123.8nT, with50 lower. Geometry-only one-to-one matches across the profile also give median differences near−125nT. Matching tolerances are≤0.5m pressure-height difference and≤3m reported horizontal separation. Metre-scale GPS error, boom/antenna offsets, changing local gradients, time variation and calibration transfer error remain; this is not an independently confirmed day-to-day field change.</p>',table(pairsummary),
'<p><a href="results/profile_height_bands.csv">Height-band values</a> · <a href="results/geometry_matched_profile_pairs.csv">All geometry-selected comparisons</a>. Match selection used position and height only, never magnetic agreement.</p>',
figure('flight50_field_height_distance','Native calibrated samples and1s scalar means, pressure altitude, projected lidar clearance, and horizontal GPS radius. The258–283s pause is a user-confirmed landing and subsequent takeoff. The original first-launch pressure zero and GPS origin remain fixed. Lidar excursions during horizontal travel are not interpreted as equivalent climbs.'),
'<h2>Flight50: horizontal travel at lower altitude</h2>',
figure('flight50_horizontal_gps','Top is the first takeoff-facing direction, estimated from preflight FC yaw; bottom is behind the drone. Grey is track context. Coloured points are complete powered1s means at0.5–15m pressure altitude and≥5m GPS radius. Heights differ within this overall map; these moving observations are not all clean hovers.'),
figure('flight50_horizontal_field_distance','The9–10m pressure-altitude band contained the most eligible farther observations (37complete1s bins), selected using telemetry only. Colour shows time, crosses flag the1s attitude/current screen failure. Black connects descriptive2m radial-bin means with≥3bins; bars show SD across those1s means, not confidence intervals. The lower panel retains the actual height variation.'),
table(rad[['radius_m','pressure_m','seconds','mean_nt','sd_of_1s_means_nt']]),
'<p>The near and far radial-bin means differ by866.1nT over about16.6m of reported horizontal radius (roughly52nT/m as an apparent radial contrast). Their median pressure heights differ by about0.16m. Nevertheless, radius is not a unique geographic coordinate, moving and turning portions remain, some samples fail the motion screen, and temporal/calibration effects are unseparated. This is evidence of a measured horizontal dependence, not a verified clean ambient gradient.</p>',
'<p>At several outward passes, lidar clearance increases by many metres while pressure altitude remains near8–10m. A changed surface below the sensor is consistent with this, especially near a roof edge. The building footprint and return surface are not surveyed, so the data do not identify exactly which surface produced each return. No building-height offset was inferred from floor count.</p>',
'<h2>Flight51: GPS observations and their quality</h2>',
figure('flight51_screened_gps_map','Three motion-screened2s descriptive averages on the actual GPS track. Circle: relaxed motion hover; triangles/thick segments: moving path averages. Labels give projected lidar clearance; heights vary between observations. Dotted circles are receiver-reported horizontal accuracy, not certified confidence regions. Top is initial drone front, estimated from FC yaw. No spatial field interpolation is applied.'),
table(points,5),
'<p><b>These averages should not be treated as clean stationary values.</b> EvenP1, which passes the relaxed hover-motion screen, changes by317nT between its first and second seconds. P2/P3 move across roughly2.5m and3.7m GPS path diameters and change by623nT and519nT between halves. These are strong trends, not independent white jitter that can be eliminated by dividingSD by√N. Local gradients, sensor/boom motion and residual aircraft/calibration effects cannot be separated with these recordings alone.</p>',
figure('flight51_candidate_stability','All native points in the three mapped intervals, with each interval mean dashed. The strong within-window trends are retained. Neither smoothing nor mean subtraction is used to make the intervals look quiet.'),
'<p>The older38+47 correction gives almost the same instability: about192,357 and319nT sampleSD forP1–P3. Changing between these two frozen calibrations does not resolve it. No original strict hover passes in51; only one interval passes the relaxed hover-motion screen. Additional moving averages are a separate tier, declared after inspecting telemetry and before inspecting their magnetic flatness.</p>',
figure('flight51_field_height','Full powered Flight51 field and height context. Shading marks the three mapped intervals. Field values elsewhere on the track were not promoted to point truth.'),
'<h2>Methods, uncertainty and reproduction</h2>',
'<p>Original ZIPs remain unchanged. Available18-bit ADC bounds, sequence continuity, alternating SET/RESET polarity and exact disjoint-pair reconstruction passed. Affine TIMESYNC P90 residuals are0.654ms and0.683ms. Both logger closures are incomplete: available data are checked, unrecorded tails are unknown. The magnetometer had not reached its configured120s warmup target at arming; that threshold is not a demonstrated physical settling time.</p>',
'<p>Scalar values are computed per native paired vector before non-overlapping1s or2s means. Weighted scalar-bin means are checked against their underlying native samples. No vector averaging before magnitude, new-flight parameter fitting, current regression, magnetic outlier rejection or mean alignment was used. The47-only source parameters were frozen before these flights. Agreement with another correction is model sensitivity, not independent absolute validation.</p>',
'<p>Pressure altitude uses the <a href="https://www.weather.gov/media/epz/wxcalc/pressureAltitude.pdf">NWS standard-atmosphere pressure-altitude relation</a>, subtracting the pressure altitude at the median unarmed low-current reference pressure. Reference samples are within20to5seconds before the inferred first flight span. No subsequent zero or drift correction is applied, including after the landing in50. Standard-atmosphere scale error, weather drift, airflow and sensor errors limit geometric-height accuracy. The legacybaro_relative_m column is the fused FC GLOBAL_POSITION_INT relative altitude, not this pressure-derived channel.</p>',
'<p>Mapping positions are GPS-antenna locations in WGS84. The exact magnetometer/antenna lever arm has not been surveyed; a roughly60cm forward boom adds an unresolved offset. Receiver-reported horizontal accuracy is typically1–2m during flight and can be worse at the preflight origin. Heights, GPS path footprints and motion tiers are exported for every map observation. SampleSD describes variability, not the accuracy of its mean or the local field. No independent reference magnetometer, surveyed positions, absolute gain calibration, thermal correction or cross-day base-field correction is available.</p>',
'<p><a href="README.txt">Reproduction and column definitions</a> · <a href="results/assessment.json">Assessment</a> · <a href="results/verification.json">Verification</a> · <a href="inventory.json">Archive hashes</a> · <a href="results/flight_50_calibrated_native.csv">Flight50 native calibrated data</a> · <a href="results/flight_51_calibrated_native.csv">Flight51 native calibrated data</a> · <a href="results/all_window_checks.csv">All eligible2s checks</a> · <a href="results/all_scalar_1s.csv">All plotted scalar means</a></p></body></html>']
report='\n'.join(parts)
for n in [47,48,49,50,51]:report=report.replace(f'Flight{n}',f'Flight {n}')
if (ROOT/'full_maps/index.html').exists():
    marker='<h2>Flight50: field versus vertical height</h2>'
    # The rendered prose adds spaces to flight names below; accept either version.
    marker=marker if marker in report else '<h2>Flight 50: field versus vertical height</h2>'
    assert marker in report
    report=report.replace(marker,'<p><a href="full_maps/index.html">Updated: full0.5s field/variability maps,3D tracks, peak-height/radius values and the farthest run</a></p>'+marker,1)
(ROOT/'report.html').write_text(report)
# Include the maintained README in the export without rewriting it.
inventory=json.loads((ROOT/'inventory.json').read_text());checks=[]
for r in inventory:
    digest=hashlib.sha256(Path(r['archive']).read_bytes()).hexdigest();assert digest==r['sha256']
    checks.append(dict(flight=r['flight'],archive_sha256_unchanged=digest))
source=ROOT.parent/'flights_0048_0049/tl47_only_on48/results/frozen_47_only_models.json'
assert hashlib.sha256(source.read_bytes()).hexdigest()==a['model_sha256']
verification={'model_sha256':a['model_sha256'],'fit_on_new_flights':False,'archives':checks,
    'checks':['ADC sequence/polarity/bounds and paired reconstruction','previous48prediction parity with frozen47-only model','native scalar mean preservation',
        'unchanged2s motion screen plus separately declared moving tier','geometry-only cross-day pairing','all seven scientific plots rendered and inspected'],
    'map51':'Motion-screened descriptive averages with nonstationarity exposed; no claim of a validated clean magnetic map.'}
(O/'verification.json').write_text(json.dumps(verification,indent=2))
for link in re.findall(r'(?:href|src)="([^"]+)"',(ROOT/'report.html').read_text()):
    if not link.startswith('https://') and link!='review_bundle.zip':assert (ROOT/link).is_file(),link
project=next(p for p in ROOT.parents if (p/'INDEX.html').exists());index=project/'INDEX.html';markup=index.read_text()
if 'flights_0050_0051/report.html' not in markup:
    marker='<section><h2>Flights 48–49: higher terrace flights</h2>';assert marker in markup
    section='<section><h2>Flights50–51: height, horizontal travel and GPS</h2><p><a href="interference_study/flights_0050_0051/report.html">Flight50 versus48/49, low-height horizontal field profile, and Flight51 GPS averages with variability</a> · <a href="interference_study/flights_0050_0051/review_bundle.zip">Review bundle</a></p><p>5December2026; unchanged hardware. Frozen47-only calibration. Strong horizontal dependence in50;51motion-screened intervals remain magnetically nonstationary and are not clean point truth.</p></section>\n'
    markup=markup.replace(marker,section+marker,1).replace('Reviewed 3 December 2026','Reviewed 5 December 2026');index.write_text(markup)
stems=['flight50_field_height_distance','flight50_height_comparison_48_49','flight50_horizontal_gps','flight50_horizontal_field_distance','flight51_screened_gps_map','flight51_candidate_stability','flight51_field_height']
files=[ROOT/name for name in ['report.html','README.txt','PROTOCOL.json','inventory.json','user_context.json','process_raw.py','analyze.py','plot_results.py','publish.py']]
files+=list(O.glob('*'));files+=[F/f'{stem}.{ext}' for stem in stems for ext in ['png','svg']]
with zipfile.ZipFile(ROOT/'review_bundle.zip','w',zipfile.ZIP_DEFLATED) as z:
    for path in files:
        if path.is_file():z.write(path,path.relative_to(ROOT))
    z.write(source,'frozen_models/47_only.json');z.write(ROOT.parent/'flights_0044_0047/results/calibration_package.json','frozen_models/38_plus47_comparison.json')
    child=ROOT/'full_maps/review_bundle.zip'
    if child.exists():
        with zipfile.ZipFile(child) as nested:
            for name in nested.namelist():z.writestr('full_maps/'+name,nested.read(name))
        z.write(child,'full_maps/review_bundle.zip')
with zipfile.ZipFile(ROOT/'review_bundle.zip') as z:assert z.testzip() is None
print('Published report, seven PNG/SVG figures, full CSV/GeoJSON, verified model/archive hashes and review bundle.')
