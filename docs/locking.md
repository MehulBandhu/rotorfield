# When can a magnetic fix be wrong?

[Back to the README](../README.md#when-can-a-magnetic-fix-be-wrong) · [Study protocol](../studies/paired_ppm/lockstudy/PROTOCOL.md) · [Individual replays](evidence/lock-flights.csv)

We wanted to know whether a position estimate could drift far from the aircraft while the estimator still reported a small uncertainty. We also wanted to know whether the IMU would help us keep track of how far we had travelled along the plan.

We replayed the simulated observations in time order. The aircraft followed a prescribed path throughout. Its position estimate had no effect on the route.

## What the estimator knew

The earlier [500-flight comparison](ppm-20km.md) included a camera-free baseline that advanced on a clock. In the later progress estimator the plan supplies nominal speed and heading as a function of estimated distance. The clock and previous magnetic readings help estimate speed and course errors. Neither of these variants has an IMU.

For the new experiment, we reused the 81 additional route centres from the progress experiment with five sets of disturbances per centre. Every method was scored on the same 405 20 km paths in GSI Block 8. Shared sensors had identical data in each pair. These routes were already examined in earlier work, so treat this as an exploratory comparison.

1. Start with a position fix uncertain by 3 m per horizontal axis. The inertial case also gets a noisy initial velocity. There are no later GPS fixes.
2. Every 0.2 s, propagate horizontal motion using simulated inertial measurements. Accumulate progress from estimated speed. The plan gives a nominal 15 m/s and course every 50 m. Once a second, use the course at the current progress estimate as a soft velocity constraint, with allowance for correlated deviations.
3. Each usable 1 Hz PPM reading is compared with the map near the current estimate, allowing for measurement delay. A local extended Kalman update can change position, velocity, progress, inertial error and magnetic offset through their covariance. Those corrections carry into the next step. If a reading is missing the state continues forward.
4. Score against the simulated path afterwards. The estimator never gets the true distance, current waypoint index or time remaining. Shortening the recording to the first 300 s reproduced the same first 300 estimates on the prefix checks.

The VIO model uses synthetic visual motion with the IMU. The plan-aided VIO cases use successive VIO displacements in the earlier progress estimator. This differs from adding the IMU to a single otherwise identical filter. Compare the methods as complete estimators. To isolate the magnetic update in the new filter, compare plan + IMU with and without the PPM.

## Results

The endpoint is the last common whole-second observation on each flight, within about 14 m of the 20 km mark. Distances are horizontal position errors. P95 is the 95th percentile across runs. A dash means the magnetic diagnostic does not apply.

| Input | Median | P95 | Ended over 500 m away | Flagged flights |
| --- | ---: | ---: | ---: | ---: |
| VIO | 151.3 m | 313.1 m | 0 | — |
| VIO + PPM | 42.1 m | 224.7 m | 2 | 32 |
| Plan + VIO | 134.1 m | 332.7 m | 0 | — |
| Plan + VIO + PPM | 36.1 m | 141.6 m | 2 | 15 |
| Plan + clock + PPM, estimated progress | 70.7 m | 545.3 m | 24 | 135 |
| Plan + IMU | 229.3 m | 607.1 m | 48 | — |
| Plan + IMU + PPM | 54.8 m | 300.8 m | 10 | 84 |
| IMU + PPM without plan | 11.8 km | 66.8 km | 372 | 382 |

The last row shows widespread divergence. Once the estimate leaves the correct area, this local filter has no global search to recover it. The nominal and actual uncertainty can then differ by orders of magnitude.

Plan + IMU + PPM finished closer than plan + IMU on 353/405 runs, VIO on 327/405, and plan + VIO on 299/405. Compared with VIO, the gain in median endpoint error was 96.5 m (95% interval 80.3–108.7 m). The P95 gain was 12.3 m (−114.2 to 110.1 m). The data do not establish an advantage at P95. We resampled 35 spatial groups of route centres in 30 km cells 2,000 times, keeping repeats and methods together. This measures variability within one survey and model.

[All scenarios](evidence/lock-summary.csv) · [Paired comparisons and intervals](evidence/lock-paired.csv)

## What counts as a possible false lock?

Starting one minute into the replay, we flag a flight when all three conditions hold for ten consecutive one-second samples.

- The actual horizontal error exceeds 200 m.
- The entire nominal 95% position ellipse fits within a 200 m circle around the estimate.
- The filter applied at least five magnetic updates in the preceding ten seconds at each sample.

The plotted radius is the ellipse’s longest semi-axis, √(5.991 × largest eigenvalue of the horizontal position covariance). A tight ellipse is the filter’s own prediction. The true position was inside even this enclosing circle at only 80.8% of eligible seconds for plan + IMU + PPM. We use truth to diagnose overconfidence after the flight. A flag by itself cannot tell us whether the filter matched a different anomaly, followed a biased signal, or underestimated its motion error. It cannot serve as an onboard warning.

![A recovered 20 km replay with two intervals above the 200 m threshold](assets/lock-recovery.png)

Of the 84 flagged flights, 74 still qualified with a 30-second rule. Changing both distance thresholds to 100 m flagged 227 flights, and changing both to 300 m flagged 34. All ten endpoints over 500 m had been flagged, yet 56 of 84 flagged flights finished within 200 m. In 37 cases the error later stayed below 100 m for ten samples with recent magnetic updates. That stricter recovery test took a median 185 s from first onset among those 37.

The illustrated flight had the peak error closest to the median peak among those 37 recoveries. Its first flagged spell started at 598 s. The error peaked at 245.4 m, the recovery spell began at 821 s, and the final error was 32.2 m. This is one example selected to show a recovery.

[Example trace](evidence/lock-example.csv) · [Uncertainty check](evidence/lock-reliability.csv)

## Which paths were harder?

We checked an additional question after seeing the failures. How different would a trace look if we moved the entire path sideways or along track? In each kilometre of the nominal plan we sampled the map every 20 m and repeated this on 16 translations of 200 m. We removed the constant difference for each translation and kept the smallest RMS mismatch. We grouped routes by the median of those 20 values.

| Difference from the closest shifted trace | Flagged | Ended over 500 m away |
| --- | ---: | ---: |
| Smallest third | 44 / 135 | 5 |
| Middle third | 27 / 135 | 5 |
| Largest third | 13 / 135 | 0 |

The straight routes had 59 flags in 205 runs and the turning routes had 25 in 200. Both comparisons are descriptive. The routes crossed different terrain, so neither isolates the effect of changing course. The next test needs new routes and an independent survey.

[Route contrasts](evidence/lock-route-contrast.csv) · [Calculation](../studies/paired_ppm/lockstudy/route_diagnostic.py)

## How much did the assumptions matter?

| Change to the plan + IMU + PPM replay | Median | P95 | Flagged |
| --- | ---: | ---: | ---: |
| Nominal case | 54.8 m | 300.8 m | 84 / 405 |
| Additional slowly varying heading error, 2° scale | 72.9 m | 388.3 m | 136 / 405 |
| Receiver noise raised to 10 nT RMS | 55.5 m | 274.5 m | 82 / 405 |
| Four times the simulated aircraft field | 140.6 m | 1,027.1 m | 287 / 405 |

Each row changes one assumption. The 10 nT case tells the filter to expect noisier readings, so it also changes the weighting. This experiment gives no evidence that a noisier receiver is preferable. Unmodelled aircraft interference is a much larger problem in these runs.

The simulation generates paths that approximately follow the plan by construction. The same survey underlies the observations and the reference map, with added spatial mismatch and height errors. Nominal altitude is 80 m. The 1.18 nT waveform result assumes a proposed TEMPOL toroid, plus additional flight errors and a 5% random missed-read probability. The IMU uses horizontal acceleration with simulated tilt, bias, vibration and linearised Earth curvature. Its independent white-noise terms are 0.707 times the reference values. We do not process raw gyro samples through a full attitude estimator or image frames through a real camera pipeline. The aircraft dynamics, environment and sensor models still need independent flight validation.

## Reproduction

The [20 km setup](../studies/paired_ppm/REPRODUCE_LONG.md) lists the local survey, waveform, F450 and build prerequisites. After preparing the curvature run, use the same Python environment from the project root on the study Mac.

```sh
cd studies/paired_ppm/lockstudy
export PYTHONPATH="$(dirname "$PWD")"
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
"$P" prepare.py
"$P" investigate.py
"$P" analyse_lock.py
"$P" route_diagnostic.py
"$P" figures.py
"$P" ladder.py
```

The source and summaries are included. The large survey, original flight logs and intermediate arrays remain local. [Filter source](../studies/paired_ppm/lockstudy/sequential.cpp) · [Replay](../studies/paired_ppm/lockstudy/investigate.py) · [Statistics](../studies/paired_ppm/lockstudy/analyse_lock.py) · [Figure sources and field notes](field-evidence.md)
