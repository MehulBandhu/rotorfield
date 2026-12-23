Terrace flights 50 and 51, 5 December 2026

We returned to the same terrace with the hardware in the same position. On
Flight 50 we landed and took off again during the pause from 258 to 283 s.

For this comparison we used the ellipsoid and eight static Tolles–Lawson terms
fitted on Flight 47 alone. We applied them to all four flights, including 48
and 49. The original report for 48 and 49 used a different ellipsoid, so use
the results in this folder to compare flights. We fitted nothing on 50 or 51.

What we measured

On Flight 50 the two seconds around the highest point averaged 41,698 nT.
The two seconds furthest from launch averaged 42,159 nT. The aircraft changed
height, pitch and current between the two. See alignment_check/README.md for
the repeat-flight comparison and the limits of that 461 nT difference.

On Flight 51, three two-second intervals passed the motion screen for mapping.
The second half of each interval differed from the first by −317, +623 and
+519 nT respectively. We kept all three without selecting for magnetic
stability or interpolating between positions. We can’t assign a stable field
value to any of these points from this flight.

The local report is report.html. In results/, flight51_screened_gps_values.csv
and flight51_screened_values.geojson record the positions, heights, path extent,
sample scatter and change within each interval. The samples are correlated.
Their scatter gives neither a standard error nor an estimate of absolute accuracy.

Reading the local files

- In results/*_calibrated_native.csv, field_nt is the Flight 47 result.
  alternative38_TL47_nt uses the Flight 38 ellipsoid with Flight 47 compensation
  to show how results depend on calibration. It cannot bound the error.
- The first reconstruction uses only the Flight 38 correction. This applies to
  flight_50_native.csv, flight_51_native.csv, the corrected_total_nt column,
  the overview plots and the highest_windows plots.
- pressure_delta_m is the change in pressure altitude from the first preflight
  reading period. We kept that zero through the landing on Flight 50.
  baro_relative_m is the flight controller’s fused altitude estimate.
- height_m is projected lidar clearance. The surface below the aircraft can
  change at the roof edge, and the lidar’s range is about 35 m. We added no
  building height to either measurement.
- Radius, right and forward use each flight’s first preflight GPS position
  and the flight controller’s heading. Coordinates refer to the GPS antenna.
  We did not correct for the distance to the magnetometer or survey the positions.

Reproducing the analysis locally

Use Python with NumPy, pandas, SciPy, Matplotlib and pyproj. Set MPLCONFIGDIR
to a writable temporary directory. The original run used the project’s virtual
environment. The following inputs come from the local archive.

- Extract the flight CSV and JSON files into input/flight_0050 and
  input/flight_0051 in this folder. Keep the local user_context.json here.
- Reconstruction uses ../flights_0041_0043/analyze.py and
  ../calibration_0038/results/revised_calibration/model.json.
- Keep input/ and results/ from ../flights_0048_0049. Its tl47_only_on48/results/
  folder supplies frozen_47_only_models.json and flight48_all_methods_native.csv.
  The comparison uses ../flights_0044_0047/results/calibration_package.json.
- The detailed check reads flight_47_native.csv from the model’s source_path.
  Make sure that path still points to the original local recording.

Run from the repository root. The last two commands produce the window and
alignment checks.

  study=studies/interference_study/flights_0050_0051
  mkdir -p "$study/results" "$study/figures"
  python "$study/process_raw.py" 50
  python "$study/process_raw.py" 51
  python "$study/analyze.py"
  python "$study/plot_results.py"
  python "$study/full_maps/analyze_details.py"
  python "$study/alignment_check/analyze.py"

The optional local export uses the original ZIP archives, their hashes in
inventory.json and the local INDEX.html. Run it in a working copy because it
regenerates report files and updates the index. The review ZIP omits raw inputs.

  python "$study/publish.py"
