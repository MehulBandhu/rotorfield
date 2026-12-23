# Off-terrace flights and calibration

We took the F450 to four sites away from the terrace. We wanted to know whether a correction fitted during one set of turns would still work on other flights. The recording numbers below match the original files. The [site notes](evidence/flight-site-context.json) are dated 3 December 2026.

## What improved

We kept the [ground calibration](calibration.md#static-calibration-from-flight-38) fixed. On Flight 47 we fitted eight Tolles–Lawson terms to the remaining changes in field strength as the aircraft turned. We then applied the same correction to two earlier flights without adjusting their means or refitting any coefficients.

| Site and recording | Time in the comparison | Ground calibration only | Ground calibration and TL |
| --- | ---: | ---: | ---: |
| A · 44 | 19.65 s | 52.8 nT | 16.2 nT |
| B · 45 | 55.05 s | 14.5 nT | 13.0 nT |

These are standard deviations within each pass. They fell considerably at A and slightly at B. We had already seen both recordings, and we had no independent field reference to check the absolute error.

We used the same powered samples at least 10 m above ground for each comparison. We interpolated the vectors to 40 Hz, applied an 8 Hz low-pass filter forwards and backwards, then sampled at 20 Hz. This was an offline calculation.

The [unfiltered comparison](vector-sensor.md#reading-the-plots) uses the original sensor pairs over these same intervals. It gives 25.4 and 21.9 nT after both corrections. Filtering removes some of the rapid variation, which explains the lower values in the table above.

[Filtered readings](evidence/flight-tl-traces.csv) · [Two-pass summary](evidence/flight47-heldout-metrics.csv) · [All models and height selections](evidence/flight47-transfer-metrics.csv)

## Four locations with GPS

![Four sites on a two-kilometre square map. The diamond marks the moving sample.](assets/flight44-47-site-map.png)

For each flight we picked the highest two-second window that passed the motion and height checks. We used telemetry to choose the window before looking at its magnetic readings. At D no window passed. We included the highest candidate to show what we recorded while moving.

| Site | Recording | Time in log | Median clearance | Mean field after both corrections |
| --- | ---: | ---: | ---: | ---: |
| A | 44 | 160–162 s | 12.9 m | 42,061.8 nT |
| B | 45 | 84–86 s | 16.2 m | 41,994.4 nT |
| C | 47 | 174–176 s | 11.1 m | 41,859.1 nT |
| D | 46 | 80–82 s | 5.3 m | 42,085.6 nT |

A, B and C each contributed 81 pairs. D contributed 91. At D, GPS speed was 0.99 m/s against our 0.35 m/s limit. The sample at C comes from the flight we used to fit the correction.

The map covers 2 × 2 km, north up in UTM zone 43N. We used the median GPS coordinates of each window. The diamond marks D in this figure. The [overview figure](field-evidence.md#four-flight-sites) uses an open circle for the same point.

Red shows higher readings and blue lower ones. Each site’s weight falls with the square of its distance from a point on the map. Outside the dashed outline, the colours are extrapolations. Only the four markers represent measurements, taken at different times and heights.

[Selection criteria](evidence/flight44-47-gps-method.json) · [Site table](evidence/flight44-47-sites.csv) · [Comparison with land stations](vector-sensor.md#comparing-with-the-land-survey)

## Raw and calibrated readings at altitude

![Four two-second samples, each with raw and calibrated readings and the corresponding distributions](assets/flight44-47-high-altitude.png)

Orange shows the magnitude of the raw vector. Blue shows the same samples after ground calibration and the in-flight correction. The difference includes both steps. The [first table](#what-improved) isolates the contribution from TL.

We kept all [334 sensor pairs](evidence/flight44-47-high-altitude-samples.csv) without smoothing, removing trends or aligning the means. Each row has its own field axis. The ten-bin histograms show the spread within these short intervals. Consecutive measurements can be correlated.

[Rebuild both figures from the published tables](../studies/investor_visuals/build_gps_maps.py)

## Field and height together

![Site B with one-second and five-second field averages above the lidar clearance trace](assets/flight45-field-height.png)

At B we corrected each sensor pair before averaging field strength in non-overlapping intervals. Blue shows [one-second means](evidence/flight45-scalar-1s.csv) with one standard deviation within each second. Black shows [five-second means](evidence/flight45-scalar-5s.csv). The lower panel shows the measured clearance, including gaps. We made no adjustment for height.

## Calibration animation

[![A slice of the fitting cost alongside repeated fits to resampled data](assets/tl-calibration-preview.gif)](assets/tl-calibration.mp4)

The left panel shows how the fitting cost changes along two directions in the eight-dimensional parameter space. The gold paths illustrate how gradient descent would approach the minimum. We used ridge regression for the actual fit.

On the right, each point represents a fresh fit after resampling blocks of the calibration flight. We used 80 refits with six-second blocks and 80 with twelve-second blocks. All eight coefficients could change. We kept the ground calibration, model, penalty and reference fixed. The contours show where these refits cluster. They leave out uncertainty in the fixed inputs.

[Full 4K animation](assets/tl-calibration.mp4) · [Fitting and resampling details](evidence/flight47-animation-method.json)

## Site and calibration limits

We moved away from the terrace to reduce local interference. We did not independently measure how uniform the field was at either location.

No training window on Flight 47 met our original 0.6 m limit on the difference between the 90th and 10th percentiles of height. After checking telemetry, we tried a 1.0 m limit. That left 73.4 s of data. We made this change before fitting the model or testing it on A and B.

We used Flight 47 alone to select the terms and the ridge penalty of 0.0001. On held-out portions of that flight, the root mean squared error in the 0.1–0.9 Hz band fell from 109.7 to 18.0 nT. This measures how well the correction fitted changes within that band. The table at the top answers a separate question about transfer to other flights.

When we returned to the terrace for Flights 48 and 49, neither flight passed the original quiet-hover checks. Flight 49 had a high interval under the relaxed criteria. Flight 48’s highest candidate failed the yaw and speed checks. We kept both out of the off-terrace comparison.

[Protocol](evidence/flight47-calibration-protocol.json) · [Model comparisons](evidence/flight47-training-cv.csv) · [Fitted coefficients](evidence/flight47-calibration-package.json) · [Source records](evidence/provenance.json)
