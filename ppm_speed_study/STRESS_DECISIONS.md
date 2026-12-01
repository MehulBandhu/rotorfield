# Stress-study additions, fixed before ensemble results

2026-11-27. The original 24-trial reports are exploratory and their p95 values are not operational bounds. Their acquisition figures are local translation alignment with exact relative motion, not lost-drone performance. Original files remain as historical records; this extension is saved in stress/.

## Ensemble and comparisons

100 stochastic trials per reported case on the same 12 route placements and one path shape. Trial i uses route i mod 12 and repetition floor(i/12); the first two repetitions reuse the original spatial fields exactly. New repetitions have new noncolliding field seeds. Every trial is paired across instruments, speed, errors and motion modes. The extra 76 fields do not create 100 independent route shapes.

Four buffer instrument cases: Lite 4.6 s / 0.5 nT; toroid 0.5 Hz / 6 nT; 1 Hz / 10 nT; 2 Hz / 25 nT. Six original speeds: 5,10,15,25,40,60 m/s. Main readings use the original nine-node moving recording-window average; a nominal stationary-point reference is retained. Core field/altitude assumptions and exclusion of platform field remain as before.

One-factor scenarios: nominal; random dropout 10%; random dropout 30%; blackout at both sharpest curve regions; rotation 5 deg/s RMS per roll/yaw component; rotation 20 deg/s; unresolved spatial field x2; 10% heavy-tail outliers; unresolved gradient exponent 0.72; no-base diurnal drift; sensor set 2 aiding. A combined adverse case uses set 2 aiding, 30% dropout, 20 deg/s rotation, x2 unresolved field, 10% outliers and no-base drift. These are stress scenarios, not measured PPM failure probabilities. Single factors keep the nominal estimator. The set-2 estimator is given its aiding grade, but not truth draws. Combined case uses its set-2 aiding prior and nominal magnetic-error model.

Design clarification before ensemble analysis: add a separate set-2 plus 30% dropout comparison, so dropout performance is not tested only with favorable aiding or confounded with the combined magnetic mismatches. This adds 2400 flights under tracking_set2_dropout/. It does not alter the original single-factor matrix or tune an estimator.

Random dropouts are Bernoulli per attempted reading, same latent uniform stream across corresponding scenarios. Turn blackout covers +/-250 m around each of two separated maxima of absolute curvature (a total nominal 1 km). Missing readings do not update magnetic weights or field covariance; prediction continues. Outlier mask is 10% Bernoulli; additive Student-t(df=3), scale 100 nT, no truth-dependent rejection. No robust likelihood is added.

The 0.72 law is a ground-data-motivated mismatch test, not a validated airborne replacement. Its global RMS amplitude is normalized to that of the 1.19 nominal law over valid survey cells, isolating shape rather than arbitrary units. Other mismatch cases alter truth only. The no-base case has 20 nT RMS / 1800 s truth drift, with the filter retaining 1 nT / 600 s.

## Aiding and rotation

Use the original nominal 1% bias/wander parameters. Also reuse the original present/sensor_model.md sensor-set-2 parameters: Gaussian heading bias 2 deg, heading wander 1 deg / 300 s, speed-scale bias 2%, white ground-velocity noise 0.3 m/s per axis at 1 Hz. Historical 2.3% drift is a route-dependent result, not a forced input; this study reports its realized drift. Both aiding streams are generated on a common 1 Hz timeline and integrated, then sampled at reading times, so instruments really share the same underlying aiding errors. This corrects the earlier cadence-dependent aiding draws. Fixed seed families are retained; the nominal rerun is a new baseline, not bit-identical to the old 24-trial data.

Rotation error = dot(angular velocity, field direction)/15.3 nT for angular rates in deg/s. Use a north-pointing field at assumed 30 deg inclination, rather than declaring one inclination for all India. Roll is about the instantaneous forward axis, yaw about local vertical. Independent 2 s-correlated angular-rate stresses have 5 or 20 deg/s RMS in each component and are averaged over the recording interval. They describe sensor-head angular motion superposed on the prescribed translation, not dynamically consistent aircraft roll/yaw trajectories. No gyro correction is assumed. Actual route yaw is included in the projection when a rotation scenario is active.

## Estimator and scoring

Retain the six marginalized field states and 1536 particles. Use the same conditional-Gaussian likelihood as the original filter. Optimize arithmetic without changing state structure; score radii only at requested checkpoints. Process and resampling random streams are separated. Prediction noise reflects integrated 1 Hz aiding noise instead of treating each sparse reading as one velocity sample. Numerical checks compare the likelihood with direct Gaussian marginalization and compare particle counts on fixed test trials.

Score at reading midpoint, plus propagated pose at availability time using the measured intervening displacement and estimated heading/scale correction. Report both explicitly; confidence radius coverage refers to the measurement epoch. For dropout cases, score predicted positions at the scheduled epochs even when the reading is missing. Include a no-magnetic-update dead-reckoning baseline at both epochs for every case. Report median, empirical p95 with route-cluster bootstrap interval, coverage, excursions, valid readings per km and first/last scores. Never infer safety from p95 or from zero observed failures.

## Regional acquisition

100 trials per instrument/aiding/prior case at 25 m/s: 4 instruments x 2 aiding grades x inside/outside prior =1600 sequences. Use the measured relative dead-reckoning path, not truth. Search a 20 x 20 km square on a full 50 m grid (401 x 401 candidates); no coarse candidate pruning. Inside-prior center offsets are uniform +/-8 km per axis. Outside-prior controls have east center offset +/-12 km, north offset uniform +/-5 km, so truth is at least 2 km outside. Invalid map cells get zero likelihood. The prior may be clipped by map coverage; save valid prior area. Reuse nominal magnetic likelihood and fit/confirmation criteria; report rejected/false fixes and boundary probability. This is a regional translation search, not full-survey recovery with unknown heading. Original 50 m confidence quantization remains a stated limitation.

## Stop-and-go

Equal time budget = 10000 / requested cruise speed seconds. Same 10 km route, truncated by time. Start at rest. Acceleration/braking limit 2 m/s^2. Stop for a complete sensor cycle (polarization, record, processing) at each stop. Use triangular motion if cruise speed cannot be reached; report achieved progress and peak speed. Test common 200 m stop spacing and original moving-reading spacing (cruise speed x cycle), because instrument-specific spacing can otherwise dominate comparison. Include the initial stationary reading only after its full cycle. No free zero-velocity update is supplied to the estimator. The same time-dependent aiding and daily-error fields continue through dwell. Report error, confidence, readings and ground covered at the same mission time, not just error at different travelled distances. A rotorcraft-style kinematic test, not a claim that fixed-wing aircraft can stop.

A continuous-flight kinematic control also starts from rest, accelerates at 2 m/s^2 and does not stop. This separates repeated-stop cost from unequal initial speed. At the original nominal 60 m/s time budget it covers 9.1 km rather than the already-cruising reference's 10 km. Its 2400 missions are stored in continuous_kinematic/. Process-noise allowance in stop/control runs conservatively uses requested cruise speed for the white heading component, including dwell; no velocity-zero pseudo-observation is added.

Optional stop preferences requested asynchronously; defaults above apply unless the user supplies alternatives before dependent runs start. No changes are written to the Downloads method/file index without a request to update it.
