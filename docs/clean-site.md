# Off-terrace flights and calibration

3 December 2026. Flights 44–47 were recorded away from the terrace, with the hardware unchanged. Flight 47 supplies the new calibration data; Flights 44 and 45 are excluded from its fit and parameter selection.

## What improved

The selected candidate adds eight static residual TL terms after the frozen Flight 38 ellipsoid calibration. Model and regularization selection use Flight 47 alone. The candidate uses ridge 0.0001; source-only validation-band RMSE changes from 109.7 to 18.0 nT. The complete [candidate comparison](evidence/flight47-training-cv.csv) retains the less successful models.

![Transfer comparison on Flights 44 and 45](figures/flight47-transfer.png)

| Evaluation flight | Baseline SD | Flight 38 + residual TL 47 SD | Evaluated duration |
| --- | --- | --- | --- |
| 44 | 52.8 nT | 16.2 nT | 19.65 s |
| 45 | 14.5 nT | 13.0 nT | 55.05 s |

These are powered samples with projected lidar clearance at least 10 m, processed at 20 Hz after the same 8 Hz vector low-pass filter. No evaluation-flight refit or mean alignment is applied. The blue bars in the figure show a separate powered ellipsoid candidate trained on Flight 47; they are not the residual TL model used in the table.

The [full transfer table](evidence/flight47-transfer-metrics.csv) retains the source flight, all candidates, and the other height masks. These are observed within-flight standard deviations, not errors against a known field. The recordings had already been examined, so the comparison is retrospective rather than prospectively blind.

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
