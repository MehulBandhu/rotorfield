Terrace flights 48 and 49, 3 December 2026

We flew twice from the same terrace with the aircraft and sensor setup unchanged.
We applied the Flight 38 ellipsoid calibration and the eight static Tolles–Lawson
terms fitted on Flight 47. We kept both fits fixed and left the flight means alone.

What we measured

We compared two seconds near the top of each climb. Clearance is the vertical
distance to the surface below the aircraft, measured by lidar.

Flight   Time        Clearance   Mean field   Sample SD   Motion check
48       106–108 s     23.75 m    41,664 nT       21 nT   Failed yaw and speed limits
49         70–72 s     28.76 m    41,685 nT       21 nT   Passed relaxed limits only

Neither interval met the strict hover criteria. We can’t tell from these readings
where the building stops affecting the field. We had no independent reference
at the aircraft. The sample SD describes scatter within each interval. The
bootstrap ranges cover only the fitted coefficients, with the ground calibration,
model, ridge penalty and reference held fixed.

The local report is report.html. The table comes from results/selected_high_windows.csv.

Reading the local files

In results/*_calibrated_native.csv, field_tl47_nt and native_corrected_total_nt
contain the field used above. raw_total_nt is uncalibrated. corrected_total_nt
and field38_nt include only the Flight 38 correction.

The first reconstruction also uses Flight 38 alone. This applies to
flight_48_native.csv, flight_49_native.csv, *_summary.json, *_height_bands.csv,
*_quiet_selection.csv, *_quiet_windows.csv and the overview and highest_windows
plots. The field_and_clearance, high_window
and field_vs_clearance plots include the Flight 47 correction. We calculated the
field magnitude for each sample before averaging over non-overlapping 1 s and
5 s intervals. We omitted incomplete intervals.

baro_relative_m is the flight controller’s fused GLOBAL_POSITION_INT.relative_alt.
The lidar_minus_launch_baro values use this estimate too. For pressure alone,
use pressure_relative_m in results/*_pressure_altitude.csv. We used a standard
atmosphere and a single preflight zero with the motors disarmed. We applied no
drift correction or rooftop offset. See results/barometric_method.json.

Reproducing the analysis locally

Use Python with NumPy, pandas, SciPy, Matplotlib, pyproj and ppigrf. Set
MPLCONFIGDIR to a writable temporary directory. These commands assume the local
flight archive. The repository alone does not include all the inputs.

Paths below are relative to this folder.

- Extract the original CSV and JSON files into input/flight_0048 and
  input/flight_0049. Keep the local user_context.json alongside this file.
- The reconstruction uses ../flights_0041_0043/analyze.py and
  ../calibration_0038/results/revised_calibration/model.json. The earlier
  comparison uses ../flights_0041_0043/results/flight_43_native.csv.
- Keep plot_height_averages.py and audit_confidence.py in ../flights_0044_0047.
  Its results/ folder must contain flight47_frozen_models.json,
  calibration_package.json, flight47_calibration_assessment.json,
  flight47_selected_bootstrap.npz and flight_47_native.csv.
- Set the survey path in analyze_frozen.py to the local Bangalore and Bangalore
  Rural .dbf and .shp files. They provide context only.

Run from the repository root.

  study=studies/interference_study/flights_0048_0049
  mkdir -p "$study/results" "$study/figures"
  python "$study/process_raw.py" 48
  python "$study/process_raw.py" 49
  python "$study/analyze_frozen.py"
  python "$study/plot_barometric.py"

The optional local export uses inventory.json, the original ZIP archives and
INDEX.html. Run it in a working copy because it regenerates report files and
updates the local index. The review ZIP omits raw telemetry and source archives.

  python "$study/publish.py"
