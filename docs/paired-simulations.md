# What the simulations tell us

[Back to Simulations](../README.md#simulations)

We tested three sensor designs on the same 100 routes, each with five sets of disturbances. These are the short replays. The [20 km study](ppm-20km.md) uses a different IMU and receiver model.

| Motion information | When we scored it | No magnetic updates | PPM-Lite | 1 Hz · 10 nT | 5 Hz · 25 nT |
|---|---|---:|---:|---:|---:|
| Plan and clock | 10 km | 186 m | 76 m | 78 m | 79 m |
| IMU | 60 s | 210 m | 171 m | 174 m | 172 m |
| Camera and IMU model | 10 km | 68 m | 38 m | 41 m | 42 m |

Each entry is the median horizontal distance between the estimated and true position. We flew the routes in simulation at a nominal 15 m/s and 80 m above ground. A separate speed check used 5 and 25 m/s. Every method had the same uncertain starting fix. The IMU and camera cases received no flight plan. The position estimates did not steer the aircraft.

## Can the IMU manage on its own?

<img src="assets/ppm-coast.png" width="100%" alt="Simulated position error over 60 seconds of inertial navigation with and without magnetic updates.">

Our F450 recordings let us check the inertial error model over short intervals. After subtracting the initial position offset, the horizontal RMS drift at 30 seconds was 46 m in simulation and 47 m in the recorded reference. At 60 seconds it was 263 m and 267 m. The recorded 60-second comparison contains just 15 overlapping windows from two flights. The fit uses four other flights.

The orange and blue curves show median (P50) and 95th percentile (P95) error, including launch uncertainty. With magnetic updates, the 60-second median fell by 38 m while P95 rose from 466 m to 476 m. At 10 km the inertial model had drifted by kilometres even with magnetics. That extrapolation falls well outside the interval we could check.

## Where did the map help?

We divided regions of the GSI survey into three groups by magnetic gradient before scoring. Here is the median error of the visual-inertial model after 10 km.

| Magnetic gradient | Trials | Camera and IMU | With 5 Hz magnetic updates | P95 without → with |
|---|---:|---:|---:|---:|
| Lower third | 170 | 70 m | 60 m | 149 → 194 m |
| Middle third | 165 | 63 m | 42 m | 145 → 125 m |
| Upper third | 165 | 70 m | 34 m | 144 → 102 m |

The upper third saw the largest median improvement. In the lower third, the worst errors grew. Across all three groups the median difference between the two distributions was 26 m, with a 95% bootstrap interval of 20–32 m. Comparing each pair of flights individually gave a median improvement of 23 m, with an interval of 14–28 m. These summaries answer different questions.

At the endpoint, 11.6% of the magnetically aided camera estimates fell outside their nominal 95% region. The estimator was overconfident. With four times the assumed aircraft disturbance, median error increased from 68 m to 86 m. Shuffling the 5 Hz sequence pushed it to 451 m. A 30-second interruption of the camera near halfway gave final medians of 69 m without magnetic updates and 43 m with them. We kept every run in the results.

## What is measured and what is assumed?

### Map

The GSI Block-8 anomaly grid uses 37.5 m cells. We withheld entire crossing lines from a separate reconstruction using the main survey lines. At 233,029 locations on 156 crossing lines, the median absolute difference was 3.1 nT and P95 was 26.9 nT. We sampled continuous stretches of those differences, rescaled for local gradient, and added height and aircraft effects. The official map and the synthetic readings share survey data. This checks interpolation and gives a disturbance model. It cannot verify flight accuracy independently.

### PPM

We assumed 0.5 nT of receiver noise per reading every 4.6 seconds for PPM-Lite. [Five stationary pairs](ppm-notes.md#repeatability) gave 0.32 nT repeatability. The proposed 1 Hz and 5 Hz devices each use four assumed standard deviations of 5, 10, 25 and 50 nT. Shorter measurements may reduce precision. The model accounts for the recording window, delay and missed readings. A separate 5 Hz waveform test gave 16.2 nT RMS under assumed receiver noise and relaxation times. Replaying that error distribution gave a 45 m median with visual-inertial aiding. None of these values establishes 5 Hz hardware performance.

### Vision

We project pairs of ground features into a simulated downward-facing camera. Their movement provides a velocity estimate. We include pixel errors, bad matches, varying height, heading error and missing frames. This is a simplified VIO model. It does not process actual video or use a satellite map.

### Estimator

A local extended Kalman filter uses samples only when they become available. It estimates motion errors, magnetic offset and correlated map error. It can lose track when the starting estimate is poor or the map is ambiguous. In some cases a lower assumed sensor noise gave worse results. The filter can give too much weight to a reading when it underestimates other errors.

## Reading the figures

![Position error against noise for the different PPM designs](assets/ppm-rate.png)

The sensor graph shows the plan-based comparison. The horizontal axis is per-reading noise. Whiskers show 95% intervals from 2,000 resamples of 30 km geographic blocks, keeping repeated runs together. Each point is a tested setting. The connecting lines are visual guides. The grey and black references show the plan alone and PPM-Lite.

[![A 10 km replay using VIO and 5 Hz magnetic readings](assets/ppm-drift.webp)](assets/ppm-drift.mp4)

In this 10 km replay the black arrow follows the true path. Orange shows the visual-inertial estimate and blue adds 5 Hz magnetic readings at an assumed 25 nT. The map colour scale clips beyond ±280 nT. The example's 22.62 m improvement is closest to the median paired improvement of 22.58 m. The two plots below it cover all 500 trials. P50 is the median. P95 is the error exceeded by about one flight in twenty.

[Still frame](assets/ppm-drift.png) · [Full replay](assets/ppm-drift.mp4)

## Data

[All scenarios](evidence/paired-summary.csv) · [Paired comparisons](evidence/paired-differences.csv) · [By magnetic gradient](evidence/paired-gradient.csv) · [Rate sweep](evidence/paired-rate.csv) · [Map check](evidence/paired-map.csv) · [IMU check](evidence/paired-imu.csv) · [Study design](../studies/paired_ppm/METHOD.md)
