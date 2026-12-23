# Flight logs and replay methods

[Overview](../README.md) · [A 10 km profile](#a-10-km-profile) · [Calibration](#calibration) · [Drone map](#drone-map) · [Four sites](#four-sites) · [Inertial replay](#what-we-know-about-drift-on-our-drone) · [Drift simulation](#simulation-model)

The sensor recordings and GPS tracks come from our quadcopter. The 10 km simulations use a different aircraft model and a regional survey. We have yet to demonstrate magnetic position correction in flight.

## A 10 km profile

![A 10 km path across the survey and the change in magnetic field along it.](assets/rf-section.webp)

The map shows a magnetic anomaly from the Geological Survey of India’s Block-8 aeromagnetic survey. The shading follows the magnetic anomaly. The ridges show how quickly that anomaly changes across the map. Thin contours are spaced at 25 nT, with stronger lines every 100 nT. The line is a simulated track over survey data.

We took the first 10 km of route b1 from the simulation set for its visible peaks and dips. The upper panel uses a smooth interpolation of the 100 m grid at a nominal 80 m above ground. The lower panel samples the same grid by bilinear interpolation every 10 m. Those points share the original survey resolution. The profile goes from +406 nT near 3.01 km to −196 nT near 3.40 km. The moving marker follows distance along the line, with time compressed for display.

[Profile values](evidence/rf-section.csv) · [Still](assets/rf-section.png) · [Figure code](../studies/investor_visuals/review/section.py)

## Calibration

We first fitted an ellipsoid to 5,300 paired samples to estimate the offset, relative gains and coupling between sensor axes. The matrix preserves volume, so the overall instrument gain still needs an external check.

No calibration window passed our original 0.6 m height-stability check. We used the [exploratory 1.0 m limit](evidence/flight47-calibration-protocol.json), which retained 73.4 seconds.

We then used 1,468 samples at 20 Hz from a separate manoeuvre to fit eight orientation terms. Three are linear in the field direction and five are quadratic. We fitted the 0.1–0.9 Hz component, with a ridge penalty of 0.0001 chosen on the calibration recording. We subtracted the fitted change relative to the mean feature vector in that recording. Both corrections stayed fixed during testing.

### Reading the animation

The animation reconstructs a search on a two-dimensional slice through the fitted objective. The original fit used a linear solver. The horizontal coordinate α scales the fitted coefficient vector. The vertical coordinate β moves along the least constrained orthogonal direction in standardised coefficient space. The point (0, 0) uses only the first calibration. The point (1, 0) recovers all eight fitted coefficients.

The search tests 32 Sobol points. The ring marks the best point so far. Starting there, 1,105 gradient steps converge on the minimum. The right panel magnifies the last part of the search. The animation skips intermediate iterations. Each colour scale shows the square root of the penalised mean square on the training recording in nT. The wider view uses a logarithmic scale. The minimum of 4.64 nT is a training score.

[Fit parameters](evidence/flight47-calibration-package.json) · [Objective and search points](evidence/rf-calibration.json) · [Still](assets/rf-fit.png)

### How we compared the recordings

We selected two existing intervals with the motors running, current above 12 A and recorded height at least 10 m on the evaluation grid. These recordings predate the calibration manoeuvre. We used the same sample times for each processing stage, without shifting the traces to a common mean. The table on the main page uses sample standard deviation, with divisor n − 1.

| Interval | Native pairs | Raw mean | After both corrections |
| --- | ---: | ---: | ---: |
| 19.65 s | 828 | 55,965.1 nT | 42,067.1 nT |
| 55.05 s | 2,329 | 47,999.7 nT | 41,996.0 nT |

The [flight plot](assets/vector-flight.png) subtracts each trace’s own mean so that we can compare the fluctuations. The table above retains the original means. A steady reading can still have an offset.

For comparison, the earlier analysis interpolated the vectors to 40 Hz, low-pass filtered at 8 Hz in both time directions and sampled at 20 Hz. This offline processing gives the smaller corrected spreads below. We used these filtered traces only for the short-pass simulation input.

| Interval | Filtered samples | Raw magnitude after filtering | First step | Both steps |
| --- | ---: | ---: | ---: | ---: |
| 19.65 s | 393 | 230.0 nT | 52.8 nT | 16.2 nT |
| 55.05 s | 1,101 | 843.3 nT | 14.5 nT | 13.0 nT |

[Native vectors and all three stages](evidence/rf-readings.csv) · [Filtered time series](evidence/flight-tl-traces.csv) · [Earlier checks](evidence/flight47-heldout-metrics.csv)

## Drone map

![Position, field and pressure height on the outward and return legs.](assets/rf-transect.png)

The plus sign marks takeoff. The grey dots show the other powered samples from that flight. The x axis points right and the y axis points forward relative to the drone’s initial heading. We grouped readings into half-second intervals and plotted the average field at the median GPS position. There are 564 powered intervals with positions. The highlighted 56 intervals cover the excursion that reached farthest from takeoff, selected by GPS distance alone. One line connects successive points in time. We leave unsampled ground blank.

The upper trace shows the corrected field in microtesla, the lower trace the change in pressure altitude from the ground reference. Median pressure height was 5.6 m going out and 10.8 m coming back. The receiver reported median horizontal accuracy of about 1.5 m, comparable to the spacing between parts of the track. Height, current, motion and position all changed together.

This later flight used an ellipsoid and eight orientation terms fitted on the same calibration manoeuvre, whereas the earlier comparison used an independent ellipsoid fit. We did not fit either model on this survey.

[Powered positions](evidence/rf-track.csv) · [Outward and return samples](evidence/rf-transect.csv)

## Four sites

These sites span about 1.3 km in a separate set of flights. The left panel uses local easting and northing relative to the circular marker. The right aligns each site with its mean corrected field and one sample standard deviation either side. Each window lasts two seconds.

![The four two-second windows, with their spread and position.](assets/rf-sites.png)

Three windows met the relaxed stability screen. The open diamond failed the speed check. The triangle comes from the calibration recording itself. With so few locations and different heights, we cannot infer what lies between them.

[Site measurements and screening](evidence/flight44-47-sites.csv) · [Individual readings](evidence/flight44-47-high-altitude-samples.csv)

## What we know about drift on our drone

![Inertial drift after we withheld GPS from the estimate.](assets/f450-inertial.png)

We replayed six short flights using five seconds of GPS-aided motion and attitude to initialise each window. We then withheld GPS from the inertial estimate and used it for comparison. The windows overlap, so each row contains fewer independent observations than the count suggests. Longer windows come from a smaller subset of the recordings.

| Time since last GPS update | Windows | Median horizontal difference from GPS | 90th percentile |
| --- | ---: | ---: | ---: |
| 10 s | 73 | 2.81 m | 6.73 m |
| 30 s | 61 | 42.31 m | 72.63 m |
| 60 s | 43 | 254.16 m | 451.28 m |

The [replayed windows](evidence/inertial-windows.csv) measure combined errors in the reconstruction. They do not isolate individual sensor biases. The longer circular simulation failed a control check. We kept this profile out of the 10 km comparison below, which assumes a separate ground-speed measurement.

To build a profile for this aircraft, we need time-aligned onboard increments in angle and velocity, bias estimates, magnetometer readings, motor current, height and a separate reference track. We would fit the profile on one group of flights and compare the predicted drift and magnetic residuals with new flights.

## Simulation model

We used the first 10 km of every route in the second set of 100 random routes in the Orca simulator. Each run starts with an uncertain position and receives no later GPS fixes. The aircraft follows a prescribed track. The position estimates do not steer it.

The baseline integrates ground velocity using the measured heading. This assumes an independent ground-speed sensor. The magnetic estimate also compares simulated readings with the Geological Survey of India’s Block-8 aeromagnetic survey. It maintains 6,000 possible states and updates their weights once per second. All comparisons share the same route, wind, start, heading and velocity measurements. Seeds run from 121000 to 121099.

| Model input | Assumption |
| --- | --- |
| Flight | 25 m/s airspeed, nominally 80 m above ground |
| Initial position | 5 m standard deviation per axis |
| Body-frame ground velocity | 1 Hz, 2% constant scale error standard deviation, 0.3 m/s white noise per axis |
| Heading | 2° bias standard deviation, 1° correlated wander with a 300 s time constant |
| Magnetic reference case | 5 nT RMS per 10 Hz sample, half the variance white and half dependent on heading. Only the white part averages down at 1 Hz. |
| Field model | Survey and core field plus unresolved spatial variation, line levelling error, height error, daily variation and a constant offset |

### What the flight logs change

The reference case is an engineering assumption. To test sensitivity, we added fluctuations from two different sources to the same reference readings.

- Short passes. We averaged complete seconds of the two filtered recordings, giving 19 and 55 values. We removed each pass mean separately. The one-second values had sample standard deviations of 6.94 and 4.42 nT.
- Moving pass. We averaged successive pairs of half-second bins from the excursion and removed the overall mean. These 28 values had a sample standard deviation of 379 nT. The changes include real spatial and altitude effects. Adding all of them again deliberately stresses the estimator.

Each extra input was drawn in contiguous eight-second blocks with replacement. Short passes had equal selection probability per block. We used the same estimator settings throughout. Block boundaries can introduce jumps, the short recordings cannot capture long-term behaviour, and some interference may be counted twice. Neither case establishes a noise specification for the aircraft.

### Results at 10 km

![Position errors on 100 paired simulations](assets/rf-paired.webp)

| Scenario | Median | 90th percentile | Largest | Better than motion alone |
| --- | ---: | ---: | ---: | ---: |
| Motion alone | 327 m | 610 m | 1,259 m | — |
| Reference magnetics | 21 m | 62 m | 102 m | 100/100 |
| With short-pass variation | 49 m | 194 m | 1,042 m | 93/100 |
| With moving-pass variation | 675 m | 1,223 m | 2,180 m | 23/100 |

We measured horizontal distance from the simulated true position. The left panel plots the median at 100 m intervals with the 10th and 90th percentiles across routes. These are spreads across trials. On the right, the horizontal axis is motion-only error and the vertical axis is error with magnetic aiding. The diagonal marks equal errors. The final frame includes all 100 pairs.

This test uses a single survey at one nominal height. The map used to generate readings and the map used by the estimator share the same underlying survey. A separate flight over an independently acquired map is the next check.

[All paired errors](evidence/rf-drift-trials.csv) · [Still](assets/rf-paired.png) · [Simulation driver](../studies/investor_visuals/review/trials.py) · [Figure sources](../studies/investor_visuals/review/README.md)

## Later terrace recordings

None of the [four later recordings](evidence/rf-later-flights.csv) passed our strict hover check. On recording 51, even the two-second window that passed the relaxed check changed by [317 nT between its two halves](evidence/rf-flight51.csv). We kept these results separate from the quieter flight sites.

## Recording index

| Measurement | Original log |
| --- | --- |
| Initial ellipsoid | 0038 |
| Short and long test windows | 0044 and 0045 |
| Four-site comparison | 0044 through 0047 |
| Orientation fit | 0047 |
| Out-and-back track | 0050 |
| Short inertial replay | 0044 through 0049 |

We also [compared overlapping passes](../studies/interference_study/flights_0050_0051/alignment_check/README.md) from the later terrace flights. The offsets fitted at low altitude were over 100 nT, and just one and ten matched pairs remained at higher altitude. We kept the original field readings unchanged.
