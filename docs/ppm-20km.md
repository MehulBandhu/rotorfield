# How we simulated 20 km of flight

[Back to the replay](../README.md#how-much-drift-can-we-correct)

We compared position estimates on 500 simulated flights over the Geological Survey of India’s Block 8. All methods saw the same routes and starting errors. Where two methods used the same sensor, we gave them the same recording. The estimated position never steered the aircraft.

## Results

| Motion information | Median at 10 km | Median at 20 km | 95th percentile at 20 km |
| --- | ---: | ---: | ---: |
| Camera and IMU (VIO) | 70.5 m | 149.1 m | 304.5 m |
| VIO + PPM | 39.6 m | 40.7 m | 194.9 m |
| IMU | 5.47 km | 38.11 km | 79.28 km |
| IMU + PPM | 2.08 km | 15.37 km | 69.20 km |
| Plan and clock | 201.1 m | 360.2 m | 837.2 m |
| Plan and clock + PPM | 80.1 m | 118.3 m | 675.8 m |

The median error for VIO plus the PPM grew by 1.0 m from 10 to 20 km. The 95% bootstrap interval for that change ran from −2.2 to +6.5 m. The 95th percentile grew from 137.6 to 194.9 m. The typical error levelled off over this stretch. Some estimates continued to drift.

At 20 km, adding the PPM to VIO reduced the median by 108.4 m (95% interval 97.1–116.4 m). The median improvement within a single pair of flights was 93.2 m. The two numbers differ because the flight with the middle error can change when we add the PPM. We kept every run, including the 62 where magnetic aiding made VIO worse.

![Median error by distance in the 500-flight study, including the clock-based comparison.](assets/ppm-distance.png)

The plan-based estimate beat VIO on 272 of 500 flights. That’s 54.4%, with a 95% interval of 49.0–59.6%. The median curves cross around 12 km, but the comparison doesn’t establish a reliable crossover distance. A plan supplies direction and speed information that the IMU-only comparison lacks.

## The proposed PPM

We chose the receiver setting before scoring any routes. TEMPOL changes how quickly the sample polarises and how quickly its signal decays. We used [published low-field relaxation measurements](https://doi.org/10.1038/s41467-021-24248-9) to motivate changing both rates together. The relaxation times and receiver noise below are design assumptions. We have no measurements from a flying TEMPOL toroid.

- We allowed 420 ms for polarisation, 500 ms for capture and 80 ms for switching and processing. Each second has a 5% chance of a missed reading.
- Starting from assumed times of 1.5 s and 1.2 s, we increased both relaxation rates by the same amount and added 0.6 per second of transverse dephasing. We tested 11 settings with 2,048 synthetic waveforms each, using the project’s 1 Hz toroid receiver noise model. We fitted a decaying sinusoid to 512 Hz complex baseband samples.
- The lowest simulated RMS error occurred at T₁ = 0.462 s and T₂* = 0.341 s. A separate 16,384-waveform check gave 1.18 nT RMS and 2.31 nT at the 95th percentile of absolute error. This is an optimistic stationary signal model. It excludes extra per-cycle jitter and doesn’t establish the best possible chemistry.
- For each simulated flight we drew receiver errors from those validation waveforms. We weighted the changing field over the readout to approximate a phase fit, with an effective delay of 0.350 s. We added aircraft and map errors separately. We did not simulate the full moving waveform, receiver saturation or thermal drift of a specific circuit.

## Motion and map

We selected 100 route centres on a 12.6 km lattice across three bands of magnetic gradient. Half the routes turned. Each route had five sets of disturbances. Nominal speed was 15 m/s and nominal height was 80 m. We started with 3 m of uncertainty per horizontal axis and no subsequent GPS fixes.

### Inertial model

We used a calibrated, higher-grade IMU scenario. The reference random walks were 0.09°/√h and 0.008 m/s/√h from the [ADIS16495-1 data sheet, table 1](https://www.analog.com/media/en/technical-documentation/data-sheets/ADIS16495.pdf#page=4). In the main run we reduced the independent white-noise amplitudes to 70.7% of those values. We kept the common angular noise of 0.04°/√h, acceleration noise of 0.0005 m/s/√s, residual gyro bias of 2°/h and equivalent acceleration bias of 0.0005 g. The bias values are assumed per-axis standard deviations after calibration. The launch velocity uncertainty was 0.095 m/s per axis.

We used a [linearised horizontal inertial model](https://www.ucalgary.ca/engo_webdocs/KPS/99.20127.AMohamed.pdf) with gravity curvature at an Earth radius of 6,371 km. The simulation projects the sensor input in the launch frame. The estimator compensates gravity using its own position. Removing the curvature term left the main conclusion unchanged. The 20 km inertial errors are extrapolations well beyond our 60 seconds of F450 reference data. Large misses indicate loss of tracking. They are poor predictors of the specific distance a real aircraft would miss by.

### Camera model

The visual-inertial estimate uses simulated motion of 24 ground features at 5 Hz, with errors in height, heading and image position, false correspondences and missed frames. This is a simplified model of visual odometry aided by an IMU. We haven’t processed flight video or tested the upgraded IMU in flight.

### Magnetic map

We used a 37.5 m GSI grid with correlated disturbances drawn from continuous survey-line discrepancies longer than 20 km. The synthetic sensor and matcher share the underlying GSI grid. We varied the height, heading, load, field offset and drift. See the [map check](evidence/paired-map.csv). An extended Kalman filter makes causal updates, downweights large discrepancies and stops magnetic updates outside the grid or when its combined horizontal uncertainty exceeds 1.5 km. No failed estimates were removed.

## What changes the result?

| VIO with magnetic updates | Median at 20 km | 95th percentile |
| --- | ---: | ---: |
| 1 Hz toroid model | 40.7 m | 194.9 m |
| Original inertial white noise | 42.1 m | 191.6 m |
| 1 Hz with 10 nT receiver noise | 42.1 m | 194.7 m |
| Earlier 5 Hz design with 25 nT receiver noise | 45.7 m | 241.8 m |
| Four times the assumed aircraft interference | 138.1 m | 876.7 m |

The reduction in inertial white noise changed the median by 1.4 m, with a 95% interval of −1.3 to +4.0 m. We couldn’t resolve a clear improvement from that change alone. Strong aircraft interference had a much larger effect and produced some very large misses.

## Reading the animation

The black arrow follows one true path. We picked the flight whose improvement at 20 km was closest to the median paired improvement. The numbers beside the map are for that flight. The bottom curves show all 500 flights. Both map panels use the same nonlinear colour scale with stops at 0, ±50, ±200, ±700 and ±4,000 nT. The map uses interpolation for display.

We sampled horizontal position error every 20 m. For 95% intervals we resampled 37 geographic groups of route centres in 30 km cells 2,000 times, keeping all five runs of a route together. The intervals describe variation across simulated routes. They exclude uncertainty in the sensor and environmental assumptions.

## Data

[Error by distance](evidence/ppm-20km-distance.csv) · [All 500 flights](evidence/ppm-20km-flights.csv) · [Paired differences](evidence/ppm-20km-paired.csv) · [Signal sweep](evidence/ppm-20km-signal.csv) · [Earlier 10 km study](paired-simulations.md)

In the CSV files, T indicates the proposed toroid, none means no magnetic updates, ref restores the reference inertial noise, 4x increases aircraft interference and 10nT and 5Hz identify alternative receiver assumptions. All position errors in the files are in metres.
