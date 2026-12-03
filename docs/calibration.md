# Calibration and parameter choices

The work contains physical sensor calibration, fitted uncertainty models, model selection, and assumed simulation parameters. Keep those categories visible when comparing results.

## Current candidate: Flight 47

The latest candidate uses eight static residual TL terms fitted on Flight 47, after the fixed Flight 38 ellipsoid calibration. Flights 44–47 were off the terrace; hardware was unchanged. On the evaluation samples above 10 m, Flight 44 SD changes from 52.8 to 16.2 nT and Flight 45 from 14.5 to 13.0 nT, using identical processing and no evaluation-flight mean alignment.

The [off-terrace results](clean-site.md) include the animation, complete comparisons, and processing details. The [calibration package](evidence/flight47-calibration-package.json) preserves the actual coefficients and reference convention. The fit uses Flight 47 alone, but the evaluation is retrospective and absolute field accuracy remains unverified.

## Static calibration from Flight 38

The revised ellipsoid fit uses 5,300 globally disjoint SET/RESET pairs from Flight 38, with `2 <= t < 124.5 s` and 3D angular rate below 60 degrees/s. No additional filtering is used for this fit.

The later site clarification identifies Flight 38 as props-off, roughly 2 m above the terrace. The external field's spatial uniformity was not demonstrated. This matters because the current residual fit still inherits that fixed baseline.

For a raw vector in microtesla:

```text
B_cal = C (B_raw - b)
total_nT = 1000 * norm(B_cal)

b = [14.34131534, 6.99965056, -1.64828080] microtesla

C = [[1.01717789, 0.01746070, 0.02904649],
     [0.00000000, 0.99001904, 0.00820117],
     [0.00000000, 0.00000000, 0.99302354]]
```

The displayed parameters are rounded. The [original model](evidence/flight38-static-model.json) preserves full precision. The determinant-one convention retains nominal raw overall gain; the fitted radius of about 41.477 microtesla is not an independent absolute field reference.

The in-sample scatter is about 67.5 nT. [Validation rows](evidence/flight38-static-validation.csv) include blocked time folds, alternating time blocks, and orientation splits. The turns-only to tilts transfer is much worse, and the reverse orientation fit is rejected. Those failures remain in the table.

The frozen model is then transferred to Flights 37 and 39. [Flight metrics](evidence/static-calibration-flight-metrics.csv) retain raw, spherical, and ellipsoid comparisons for both evaluation recordings as well as the calibration recording. Observed scatter includes real field variation, motion, and interference; it is not isolated sensor noise.

Source: [revised_calibration.py](../studies/interference_study/calibration_0038/revised_calibration.py).

### Selected Flight 37 intervals

![Flight 37 selected two-second intervals and their empirical field distributions](figures/flight37-selected-intervals.png)

The supplied figure shows four selected two-second intervals and their sample distributions after correction. The displayed standard deviations are about 23–25 nT. These describe the selected observations, rather than sustained flight accuracy or isolated sensor noise. The caption states that no extra smoothing or detrending was applied.

## Earlier pooled TL residual fit

The selected pooled candidate uses 16 reduced TL terms plus three current-direction terms after static calibration. Flights 41 and 42 supply the eligible source data. Leave-one-source-flight-out validation chooses the model and ridge value; the retained candidate uses ridge 1. Validation-band RMSE is about 36.5 nT for the baseline and 32.6 nT for the candidate.

Flights 37 and 43 are excluded from fitting. They show modest scatter reductions and nonzero mean shifts. The pooled extension was chosen after earlier transfer results had been inspected; a fresh recording is still needed for a prospective test.

The [coefficient table](evidence/tl-candidate-coefficients.csv) includes the feature names and conditional resampling intervals. These are analysis parameters, not deployed coefficients or confidently identified physical airframe properties. The [training table](evidence/tl-pooled-training-cv.csv) retains the other source groups and models.

## Map-error calibration

The operational sparse-map study fits map-fill error scales on six development patches, separate from final tracking-test geography. It estimates residual spatial correlation and evaluates raw position-radius coverage separately from empirically inflated radii.

The [saved field-error parameters](evidence/map-error-calibration.json) and [radius factors](evidence/position-radius-calibration.json) are retained unchanged. Coefficients need the feature definitions in the original study to be interpreted; they are not standalone sensor specifications. Radius inflation changes reported uncertainty, not the position update.

Sources: [map-error calibration](../studies/operational_gap_study/calibrate.py), [study record](../studies/operational_gap_study/README.txt).

## Neural model selection

The checkerboard experiment selects its checkpoint from geographic validation loss. The final training checkpoint is also evaluated to expose late overfitting, rather than silently replacing it with the best training fit. See the [method](../studies/checkerboard_study/METHOD.md) and [training curves](figures/checkerboard-training.png).

## Simulation assumptions

The [short-flight protocol](../studies/short_flight_study/PROTOCOL.json) records the IMU white-noise inputs, residual bias scenarios, launch priors, particle counts, and scoring rules. Datasheet white noise and assumed residual bias are distinguished there. The proposed toroid specifications and dropout scenarios are not measured flight performance; the [PPM assumptions](../studies/ppm_speed_study/DECISIONS.md) and [stress decisions](../studies/ppm_speed_study/STRESS_DECISIONS.md) preserve those choices.
