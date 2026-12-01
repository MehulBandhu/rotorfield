MEASURED-SENSOR SHORT-FLIGHT MAGNETIC NAVIGATION — 1 DECEMBER 2026

Purpose
Test whether short F450 flights can localise or navigate on the supplied GSI
Block-8 map. These are simulation results, not demonstrated flight performance.
Open report.html for results and figures after make_report.py completes.

Reproduce (from the magnnav workspace; existing frozen inputs are preserved)
  export MPLCONFIGDIR=/private/tmp/magnav_mpl
  export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
  PY=/Users/mehulbandhu/Projects/orca-magnav-drive/.venv/bin/python
  $PY short_flight_study/prepare.py
  $PY short_flight_study/run.py check
  $PY short_flight_study/run.py all
  $PY short_flight_study/make_report.py

Inputs/provenance
PROTOCOL.json freezes the sampling, thresholds, particle counts and assumptions.
data/map.npz is a local snapshot of the existing 100 m reprojection of GSI's
37.5 m gradient-enhanced grid. No unobserved holes are filled. Flight lines were
300 m apart and nominally 80 m above ground. This is not a validated map at the
3 m height of the actual F450 recording. The native survey README is authoritative:
/Users/mehulbandhu/Downloads/MAGNETIC/DATABASE/XYZ/README_MAG.txt
/Users/mehulbandhu/Downloads/MAGNETIC/GRIDS/GRID/README_TAIL_TMI_GE.txt
Prior project metadata/checks:
/Users/mehulbandhu/Projects/orca-magnav-drive/flights/GSI_CHECK.md
Source hashes are recorded in PROTOCOL.json and provenance.json.

Sensor model
Flight38 static ellipsoid calibration, transferred without refitting to Flight37
and Flight39. This is NOT a flight-qualified dynamic Tolles–Lawson model. Globally
disjoint SET/RESET pairs are about 42 Hz. Flight37 quiet first differences give
~21 nT rapid variation. The whole corrected airborne flight gives ~262 nT scatter.
The flight has no independent clean-field/position reference: real magnetic field,
motion and sensor interference cannot be uniquely separated. We conservatively
fit its one-second semivariogram with two stationary OU processes at fixed 5 s
and 60 s timescales. The resulting long-run model scatter need not equal the
finite-record sample SD. It extrapolates a ~310 s flight to longer simulations.
Flight39 has only ~28 s of airborne data: its extrapolation is a stress scenario.

A 500 nT flight-constant scalar bias prior is an engineering assumption informed
by calibration-bootstrap sensitivity, not a certified accuracy specification.
Unmeasured absolute gain and heading-dependent calibration errors are not fully
identified by these flights. The quieter 25/50 nT OU scenario is an improvement
target, not measured sustained in-flight performance.

Truth and estimator
World in run.py creates the hidden position, velocity, actual IMU errors, fixed
spatial map discrepancy and magnetic observations. Filter in engine.py receives
only map, noisy body acceleration, noisy yaw and packet-average field values.
After launch it receives no true position, true velocity, true acceleration,
true yaw, true bias, spatial discrepancy grid, waypoints-as-position fixes or GPS.
Known launch: noisy 5 m-coordinate prior and stationary initial velocity prior.
Unknown launch: uniform valid map positions inside a fixed geographical tile or
whole supplied survey. Giving a 10 km tile intentionally supplies coarse position
information. Tiles are not centred on truth. Initial yaw knowledge (3 deg SD)
is assumed in all cases: fully unknown heading is not tested.

The filter is a Rao–Blackwell particle filter. It samples horizontal position,
velocity, constant body accelerometer bias, yaw error/bias and bounded effective
gravity leakage. A conditional four-state Gaussian filter marginalises constant
magnetic offset, two temporal OU components and an approximate map-error OU state.
The true 100 nT map mismatch is one fixed, independent, smooth 2D random field,
shared across flights. The filter uses an along-track OU approximation; covariance
on revisiting the same place is not represented exactly. The 60 m lower-height
stress uses first-order derivative times height change; it is not validated
downward continuation. The estimator still uses its nominal 80 m reference map.

IMU limitations
This is an attitude-stabilised planar inertial model, NOT a validated full 6DOF
Pixhawk 2.4.8 emulator. Its body accelerometer residual bias and effective gravity
leakage each have 0.02 m/s2 SD per horizontal axis (2 mg; equivalent gravity
projection about 0.12 degrees). Leakage has a 60 s correlation time. Initial yaw
SD is 3 degrees; residual yaw gyro bias SD is 0.01 degree/s. Barometric height
does not provide horizontal velocity. Initial velocity SD is 0.1 m/s around rest.
Residual biases are assumptions; half/double sensitivity tests are reported.
MPU6000 typical white-noise values (representative legacy Pixhawk IMU, actual
board chip unverified) are from the manufacturer: 400 ug/sqrt(Hz) acceleration
and 0.005 degree/s/sqrt(Hz) gyro, using the one-sided ASD convention.
Factory zero-rate tolerance is NOT used as a calibrated gyro bias.
  https://product.tdk.com/system/files/dam/doc/product/sensor/mortion-inertial/imu/data_sheet/mpu-6000-datasheet1.pdf
ArduPilot explains why low-cost IMU-only horizontal navigation needs aiding:
  https://ardupilot.org/copter/docs/common-non-gps-navigation-landing-page.html

Aggregation
Hidden motion and noisy readings are generated at 1 Hz (white magnetic samples
represent averages of ~42 native pairs each). Five readings become one causal
packet available at its end. Every particle integrates the same five noisy IMU
inputs and averages the map along its own five predicted positions. The OU
average/end-state cross covariance is included, not five independent likelihoods.
1/2/5 s packet tests replay exactly the same raw observations, path and IMU noise.
No extra independence or SNR is obtained by simply duplicating samples.
The OU proxy does not identify causal yaw/current-dependent interference. Transfer
from a short low-altitude hover to longer forward flight is an unvalidated assumption.

Sampling and selection
180 random routes: 10 per starting-gradient tercile per length, 0.5/1/2/3/4/5 km.
Gradients are smoothed over 1 km. Actual along-route median gradient is recorded;
long paths can cross categories. Directions and smooth turns are random. Routes
were frozen before observing navigation outcomes. These are prescribed-motion
localisation/tracking trials, not closed-loop point-B navigation.

Map-only region selection: rank 1,000 random bent 1.25 km probe routes by the
smaller eigenvalue of the centred 2D map-gradient matrix. Centring removes a
constant field-offset degree of freedom. A strong single straight slope does
not identify two coordinates and an offset. Retain five sites >10 km apart.
Rank 1 is then tested on 30 fresh starts/headings/noise seeds, ten each at
0.5/1/1.25 km. All repeats are reported. This tests a deliberately favourable
map-selected site, not an unbiased regional average and not a proven flight site.

Closed-loop test
Known launch, noisy inertial and magnetic inputs only. The controller follows
100 m-spaced planned waypoints using estimated position and velocity, slows for
B, then returns to its estimated launch coordinate. The physical plant follows
bounded commanded horizontal acceleration plus a small disturbance, with attitude
stabilisation assumed. No true position/velocity feedback controls it. GPS is used
only in an imagined later validation flight, not in these simulations.
The DR-only controller is flown separately with matched initial/noise seeds; the
two physical paths diverge through feedback. Open-loop DR is also replayed beside
the magnetic filter on exactly the same true path and inertial readings.
DR absolute-error plots use known launch only. DR columns in unknown-prior raw
trial rows are a counterfactual known-launch replay, not an unknown-start fix;
they are excluded from unknown-start performance comparisons.
Arrival means estimated proximity; actual B/home misses are scored separately.
Normal budget: 600 s including assumed 60 s takeoff/landing/margin; hard 720 s.
The simulation allocates up to 540 s to horizontal motion. No energy/terrain or
full airframe dynamics model establishes actual endurance or operational safety.

Integrity and interpretation
Position estimates are filtered posterior means; multimodal means are not valid
fixes. Particle 95% radius is a conservative binned weighted radial quantile
around the mean, not an external accuracy guarantee. A concentrated posterior
requires radius <=100 m; successful acquisition also needs actual error <=100 m
for 20 s. Actual error is used only by the scorer. Known-start retention is NOT
counted as magnetic acquisition. Coverage and false confidence are reported.
Doubling particles with a fresh seed on 18 routes checks numerical sensitivity.
Small regularisation (2 m positions, smaller velocity/bias jitter) is used at
resampling; global mode loss remains possible. No negative result proves that
every possible Bayesian smoother would fail. CPU/flight-controller real-time
performance is not established. Route counts of ten give wide uncertainty bounds.

The 5 m/s limit is a commanded speed in the closed-loop benchmark, not an oracle
cap on true velocity. The ideal acceleration plant omits aerodynamic drag; actual
speed can depart from the command under estimation failure. Speed and distance
diagnostics are exported. Do not use these controller numbers as flight dynamics
or energy predictions.

Do not quote conditional simulation errors as flight-demonstrated accuracy.
