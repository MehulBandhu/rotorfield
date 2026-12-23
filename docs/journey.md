# How the experiments changed our approach

Two results kept coming up. A map can look convincing and still put us in the wrong place. A magnetometer can give steadier readings while its average moves further from the true field. We needed a way to check both.

## 1. What happens where the map is missing?

We started by hiding alternating squares of a magnetic survey. The networks kept getting better at reconstructing the training examples after their performance on new ground had started to deteriorate. We now choose the checkpoint on a separate validation region.

A later test seemed to show a gap size beyond which filling the map made navigation worse. We repeated the calculation with the correct field values in the gaps and kept the same uncertainty model. Much of the problem remained. That ruled out a simple explanation based on gap size alone.

We then compared different ways of filling a sparse survey on the same routes. We score the field prediction and the position estimate separately. We also check how often the true position lies inside the region the estimator reports.

[Checkerboard test](../studies/checkerboard_study/METHOD.md) · [Gap-size control](../studies/gap_crossover_study/README.txt) · [Sparse-map study](../studies/operational_gap_study/README.txt) · [GSI reconstruction](field-evidence.md#reconstructing-missing-survey-data)

## 2. How do sensor timing and motion change the result?

A PPM spends part of each cycle polarising the sample. It records the signal for only part of that cycle. The aircraft moves during both, but only motion during the recording changes the field we average into a reading.

We first changed how often readings arrived while holding the noise fixed. Then we tried shorter, noisier recordings, delays and missed readings. At 15 m/s in the 10 km test, most of the improvement came from going from one reading every 4.6 seconds to one per second. Once we changed the assumed noise with the reading rate, the advantage was less clear.

[Timing assumptions](../studies/ppm_speed_study/DECISIONS.md) · [Stress tests](../studies/ppm_speed_study/STRESS_DECISIONS.md) · [Results by speed](evidence/ppm-speed.csv)

## 3. Building the PPM and measuring the terrace

I designed the PPM-Lite board and used the instrument to [map our terrace](hardware.md#terrace-measurements). The log contains 56 readings. Only 33 passed the instrument check. We kept the quality flags because a smooth surface can hide how few points support it.

On an open plot we recorded a [second grid](ppm-notes.md#outdoor-survey) and went back to walk one row again. The best match recovered the direction to within 3°, but two neighbouring rows had very similar field profiles. On a walk outside the grid the matcher still assigned 80% of its probability to lines entirely inside it.

We don’t have a terrace comparison with the PPM and drone at the same positions and heights. The [nearest outdoor comparison](vector-sensor.md#comparing-with-ppm-lite) left a 94.9 nT difference, larger than the entire 54.2 nT range we measured across the plot.

[Hardware photographs](hardware.md) · [Repeatability check](ppm-notes.md#repeatability) · [Repeat walk](evidence/ppm-row-walk.csv)

## 4. What did the aircraft actually measure?

We fitted the ground calibration with the propellers off. On the terrace, the same hardware gave very different traces near the roof and a few metres above it. Flight 41 included landings. Flight 43 gave us a longer stretch at greater clearance.

![Individual magnetic readings and half-second means during a higher section of Flight 43](assets/flight43-measurements.png)

We picked this part of Flight 43 by height and duration. Averaging the original readings over half a second removes much of the rapid variation. The slower changes remain. Position, height, orientation and electrical load changed together, so the trace alone can’t tell us what caused them.

[Half-second means](evidence/flight43-half-second-means.csv) · [Three-flight height comparison](field-evidence.md#earlier-terrace-flights) · [Flight record](../studies/interference_study/flights_0041_0043/README.txt)

## 5. Could TL compensation improve on the static calibration?

The first full Tolles–Lawson fit used Flight 37. When we applied it to three other recordings, the scatter increased on all three. The largest change was on Flight 42, where the standard deviation rose from 120.5 to 1,283.9 nT.

![The full TL fit from Flight 37 increased scatter on each of the other flights. The vertical scale is logarithmic.](assets/tl-transfer-failure.png)

We changed the question. Once we’d corrected the sensor on the ground, how much of the remaining variation could we explain from orientation and current? A fit using Flights 41 and 42 reduced scatter a little on two other flights.

![Comparison of the ground calibration with a residual correction fitted on Flights 41 and 42](assets/tl-pooled-transfer.png)

The mean also shifted by −61.7 nT on Flight 37 and −31.8 nT on Flight 43. We had no independent reference to tell us whether those shifts were right. The bars show sensitivity to resampling the training data while keeping the model fixed.

[Full fit results](evidence/tl-cross-flight-metrics.csv) · [Pooled model](calibration.md#earlier-pooled-tl-residual-fit) · [Original protocol](../studies/interference_study/airborne_tl_study/PROTOCOL.json)

## 6. Moving the flights off the terrace

We took the same aircraft to four sites away from the terrace. We used the flight at C to fit eight orientation terms, then checked them on earlier flights at A and B. The ground calibration stayed fixed.

The correction cut the spread considerably at A and made a smaller difference at B. We had to relax the flight-height criterion to get enough training data. We also knew the test recordings already. The next comparison needs a new flight with an independent field reference and the coefficients fixed in advance.

[Four sites and fit animation](clean-site.md) · [Unfiltered readings](vector-sensor.md#reading-the-plots) · [Land survey comparison](vector-sensor.md#comparing-with-the-land-survey)

## 7. What changes when flight variation enters the simulation?

The [short flights](../studies/short_flight_study/README.txt) gave us a way to test the effect of interference on a simulated route. They covered only a few minutes near the ground. We don’t know how well they represent a longer flight at the height of the GSI survey.

On 100 simulated 10 km routes, the median final error was 327 m with motion information alone. Adding magnetic readings with fluctuations from the two short passes brought it down to 49 m. When we treated every change on the out-and-back survey as interference, it rose to 675 m. That last case includes real changes in field strength as the aircraft moved and climbed, so we use it as a stress test.

[Simulation inputs and results](vector-sensor.md#navigation-simulation) · [All 100 routes](evidence/rf-drift-trials.csv)

## 8. What would we miss by scoring only the endpoint?

In [500 simulated flights](ppm-20km.md), adding magnetic readings to visual-inertial odometry improved the endpoint on 438 flights and made it worse on 62. The median error barely changed over the second 10 km with magnetic updates, yet the 95th percentile grew.

In a [separate set of 405 replays](locking.md) we tested a flight plan, an IMU and the proposed PPM together. On 84 flights the estimate spent at least ten seconds more than 200 m from the true path while the filter still reported a tight fix and accepted magnetic updates. Of those, 56 finished within 200 m. A good endpoint could hide a long stretch on the wrong path.

We can see those errors after a replay because we know the true track. Our next question is how to recognise an unreliable fix during a flight, before using it to steer.

[Return to the project overview](../README.md)
