# Off-terrace flights and calibration

3 December 2026. Flights 44–47 were recorded away from the terrace. Flight 47 supplies the new calibration data; Flights 44 and 45 are excluded from its fit and parameter selection.

## What improved

The selected candidate adds eight static residual TL terms after the frozen Flight 38 ellipsoid calibration. Model and regularization selection use Flight 47 alone. The candidate uses ridge 0.0001; source-only validation-band RMSE changes from 109.7 to 18.0 nT. The complete [candidate comparison](evidence/flight47-training-cv.csv) retains the less successful models.

| Evaluation flight | Baseline SD | Flight 38 + residual TL 47 SD | Evaluated duration |
| --- | --- | --- | --- |
| 44 | 52.8 nT | 16.2 nT | 19.65 s |
| 45 | 14.5 nT | 13.0 nT | 55.05 s |

These are powered samples with projected lidar clearance at least 10 m, processed at 20 Hz after the same 8 Hz vector low-pass filter. No evaluation-flight refit or mean alignment is applied.

The [full transfer table](evidence/flight47-transfer-metrics.csv) retains the source flight, all candidates, and the other height masks. These are observed within-flight standard deviations, not errors against a known field. The recordings had already been examined, so the comparison is retrospective rather than prospectively blind.

## Four locations with GPS

![Two-kilometre square GPS map with one marker per flight site and red-blue estimated field](figures/flight44-47-site-map.png)

The map covers **2 × 2 km**, with one GPS marker per flight site. Each marker uses the median coordinates of the two-second interval shown below. GPS positions are projected to UTM 43N and shown north-up. Flight 47 supplied the calibration; Flight 46 is included as a diagnostic, with unchanged hardware assumed in its original analysis.

Red means higher field and blue means lower field, using one absolute nT scale. The full-square background uses inverse-distance weighting of all four site averages. The dashed outline joins the supporting sites; outside it the colour fill is extrapolated. Four readings at different heights and times do not establish a regional ground-field survey. GPS positions have metre-class uncertainty.

The site labels give the **average field at the highest usable altitude**, defined for Flights 44, 45, and 47 as the highest two-second window passing the existing relaxed motion screen. Flight 46 has no passing window, so its highest screened candidate is included as a moving-interval measurement and marked with a diamond. Selection uses height and telemetry, without choosing a magnetic maximum or a low-scatter field interval.

| Flight | Window | Median clearance | Average corrected field |
| --- | --- | --- | --- |
| 44 | 160–162 s | 12.9 m | 42,061.8 nT |
| 45 | 84–86 s | 16.2 m | 41,994.4 nT |
| 46 | 80–82 s · moving interval | 5.3 m | 42,085.6 nT |
| 47 | 174–176 s | 11.1 m | 41,859.1 nT |

Each qualifying average contains 81 native sample pairs; Flight 46's moving interval contains 91. The screen is the exploratory relaxed screen, rather than the original strict quiet-hover criterion. It checks motion, height stability, powered state, range validity, and sample count. Clearance is measured relative to the surface below the aircraft.

## Raw and calibrated readings at altitude

![Four flight groups showing raw and corrected time series with distributions on the right](figures/flight44-47-high-altitude.png)

Each group shows the same native sample pairs before calibration and after the frozen Flight 38 static calibration plus the Flight 47 residual TL correction. The upper orange trace is the uncalibrated vector norm; the lower blue trace includes both calibration steps. This comparison therefore includes the effect of static calibration as well as TL. The separate transfer table above isolates the added TL correction against the static baseline.

The matching distributions use ten bins each. Every selected sample is retained, without smoothing, detrending, or mean alignment. Each row has a separate absolute-field axis, so compare the printed means and SDs alongside the shapes. The distributions describe these short, temporally correlated recordings; they are not accuracy bounds.

Flight 46 has no qualifying stable interval. Its fourth group shows the highest candidate, 80–82 s at about 5.3 m. GPS speed was 0.99 m/s against a 0.35 m/s limit. This average is included in the overview map with its moving-interval label; it carries different measurement conditions from the three passing windows.

The [site and window summaries](evidence/flight44-47-sites.csv), [334 plotted native samples](evidence/flight44-47-high-altitude-samples.csv), and [method and source hashes](evidence/flight44-47-gps-method.json) are included. [build_gps_maps.py](../studies/investor_visuals/build_gps_maps.py) rebuilds both figures from those published tables.

## Field and height together

![Flight 45 scalar field averages and lidar clearance](figures/flight45-field-height.png)

The correction is applied to each native sample pair before forming non-overlapping scalar means. Blue is the 1 s mean with within-bin sample SD; black is the 5 s mean. Height is shown separately, with gaps preserved. No field-versus-height correction or per-flight offset is fitted.

The [1 s table](evidence/flight45-scalar-1s.csv) and [5 s table](evidence/flight45-scalar-5s.csv) retain the bin counts and completeness flags. Their native-scalar processing is different from the vector-filtered transfer comparison above, so the scatter values should not be interchanged.

## Calibration animation

[![TL parameter-fit animation](media/tl-calibration-preview.gif)](media/tl-calibration.mp4)

The [12-second 4K video](media/tl-calibration.mp4) shows a two-dimensional slice through the eight-parameter fitting objective. Height on that surface is fitting cost. Gold paths are gradient-descent replays computed for illustration; the actual calibration used ridge regression.

The right panel projects 160 existing block-bootstrap refits into the same two directions. It shows coefficient sensitivity with the static baseline, model, ridge, and reference held fixed. The contours are a visual density summary, not a Bayesian posterior or a total-error confidence region. [Animation method](evidence/flight47-animation-method.json).

## Site and calibration limits

The new location is off the terrace; it has not been independently certified magnetically clean. Flight 38, which supplies the fixed static baseline, was recorded with props off at roughly 2 m clearance above the terrace of a four-floor building. That clearance is not height above the surrounding street. The building's field and the uniformity of the calibration region were not surveyed.

No Flight 47 training window passes the original 0.6 m height-stability gate. The fit uses the disclosed exploratory 1.0 m alternative, with 73.4 s of retained training data. The [protocol](evidence/flight47-calibration-protocol.json) preserves that decision. Bootstrap ranges do not include all baseline, environmental, or gain uncertainty.

Flights 48 and 49 returned to the terrace. Neither has a strict quiet-hover window; Flight 49 has a relaxed high window and Flight 48's high candidate fails yaw and speed gates. They are separate follow-up recordings, not additional clean-site validation.

The [saved calibration package](evidence/flight47-calibration-package.json), [site clarification](evidence/flight-site-context.json), and source paths in the [evidence manifest](evidence/provenance.json) keep these distinctions with the results. The underlying working files and raw recordings remain local.
