# Calibration and parameter choices

We rotated the aircraft with the propellers off to measure how the three sensor axes responded. Then we flew a series of turns to see how much of the remaining variation we could explain from the aircraft’s orientation. The two fits use different recordings.

## Current candidate, Flight 47

Our current correction starts with the ground calibration from Flight 38. We then use three linear terms and five quadratic terms from the Tolles–Lawson model to describe how the remaining interference varies with the field direction in the sensor frame.

We fitted those terms on 73.4 s of manoeuvres away from the terrace. Flight 47 alone determined the model and the ridge penalty. We had to relax the height-stability limit to retain any training windows. The [site notes](clean-site.md#site-and-calibration-limits) explain that decision.

We tested the coefficients on two flights recorded earlier, without fitting an extra offset to either flight. On the same filtered samples at least 10 m above ground, the standard deviation fell from 52.8 to 16.2 nT on Flight 44 and from 14.5 to 13.0 nT on Flight 45. We had already inspected both recordings. The next check needs a fresh flight and an independent reference for field strength.

[Calibration package](evidence/flight47-calibration-package.json) · [Filtered and unfiltered comparisons](clean-site.md#what-improved) · [Fit animation](clean-site.md#calibration-animation)

## Static calibration from Flight 38

We rotated the aircraft with the sensor about 2 m above the terrace. We used 5,300 non-overlapping SET/RESET pairs from `2 ≤ t < 124.5 s`, keeping samples with a three-dimensional angular speed below 60°/s. We applied no additional smoothing.

An ideal sensor rotated in a uniform field would trace a sphere in three dimensions. Our readings traced an offset ellipsoid. We fitted the offset `b` and a matrix `C` to correct relative sensitivity and coupling between the axes. We didn’t independently establish that the field was uniform across the terrace, so local variation may also have affected the fit.

For a raw vector in microtesla, we subtract the offset, apply the matrix and convert the resulting magnitude to nanotesla.

```text
B_cal = C (B_raw - b)
total_nT = 1000 * norm(B_cal)

b = [14.34131534, 6.99965056, -1.64828080] microtesla

C = [[1.01717789, 0.01746070, 0.02904649],
     [0.00000000, 0.99001904, 0.00820117],
     [0.00000000, 0.00000000, 0.99302354]]
```

These values are rounded. We constrained the determinant of the matrix to one, retaining the instrument’s nominal overall gain. The fitted radius of 41.477 µT therefore can’t establish absolute accuracy.

The corrected readings had a standard deviation of 67.5 nT on the data we fitted. The [validation table](evidence/flight38-static-validation.csv) shows what happened when we left out blocks of time or whole groups of orientations. Training on turns alone gave a standard deviation of 681 nT on the tilts. The reverse fit failed to converge. We needed both kinds of motion.

![Raw and corrected magnetic field on Flights 37 and 39 using the ground fit from Flight 38](assets/static-calibration-transfer.png)

We applied the same coefficients to Flights 37 and 39. The green interval on Flight 39 highlights a flatter stretch of the trace. We didn’t establish from the motion data that the aircraft was hovering steadily there.

[Full-precision parameters](evidence/flight38-static-model.json) · [Flight metrics](evidence/static-calibration-flight-metrics.csv) · [Fitting code](../studies/interference_study/calibration_0038/revised_calibration.py)

### Selected Flight 37 intervals

![Four two-second intervals from Flight 37 and their measured field distributions](assets/flight37-selected-intervals.png)

The standard deviation within these four short intervals was about 23–25 nT without extra smoothing or detrending. Across the full airborne sample, the corrected standard deviation was 262 nT. Motion, interference and changes in the external field all contribute.

## Earlier pooled TL residual fit

An earlier full TL fit made the readings more variable on all three other flights we checked. We then tried fitting only the variation left after ground calibration, using Flights 41 and 42 together.

We tested each source flight in turn using a fit from the other. The selected model used 16 TL terms, three terms combining current with direction, and a ridge penalty of 1. Its validation error in the fitting band fell from 36.5 to 32.6 nT RMS.

| Flight excluded from the fit | Ground calibration SD | After the pooled correction | Change in mean |
| --- | ---: | ---: | ---: |
| 37 | 99.4 nT | 98.1 nT | −61.7 nT |
| 43 | 69.5 nT | 62.2 nT | −31.8 nT |

The comparison uses only the higher airborne intervals, which explains why the baseline for Flight 37 differs from the full-flight value above. The spread fell slightly on both flights, but the mean shifted as well. Without an independent reference we can’t tell whether those shifts brought the readings closer to the true field.

We chose this follow-up after looking at earlier results. The coefficient intervals describe sensitivity to resampling the calibration data with the model fixed.

[Earlier transfer plots](journey.md#5-could-tl-compensation-improve-on-the-static-calibration) · [Coefficients](evidence/tl-candidate-coefficients.csv) · [Training comparisons](evidence/tl-pooled-training-cv.csv) · [Flight results](evidence/tl-pooled-cross-flight-metrics.csv)

## Map-error calibration

In the [sparse-map study](../studies/operational_gap_study/README.txt) we used six development patches to estimate how large the prediction errors were and how they varied between nearby points. We reserved different ground for the final tracking tests.

We checked how often the true position fell inside the filter’s reported radius, then repeated the check after multiplying that radius by an empirical factor. Enlarging the radius changes the reported uncertainty. It leaves the estimated position unchanged.

[Field-error parameters](evidence/map-error-calibration.json) · [Radius factors](evidence/position-radius-calibration.json) · [Calculation](../studies/operational_gap_study/calibrate.py)

## Neural model selection

![Training and geographic validation loss from two runs of the checkerboard experiment](assets/checkerboard-training.png)

Both networks continued to improve on the fixed training examples after their errors on new ground started rising. In this [checkerboard experiment](../studies/checkerboard_study/METHOD.md) we chose the checkpoint with the lowest validation loss before scoring the separate test region. We kept the final checkpoint for comparison.

## Simulation assumptions

The [short-flight protocol](../studies/short_flight_study/PROTOCOL.json) separates IMU noise taken from specifications from assumed bias, launch conditions and scoring rules. The [timing study](../studies/ppm_speed_study/DECISIONS.md) and [stress tests](../studies/ppm_speed_study/STRESS_DECISIONS.md) vary the receiver noise, measurement window and missed readings.

For the [20 km replays](ppm-20km.md) we modelled a proposed 1 Hz toroid and a higher-grade IMU. The [lock study](locking.md) tests what happens when the aircraft strays further from the plan or produces more interference. We still need to measure the complete toroid in flight.
