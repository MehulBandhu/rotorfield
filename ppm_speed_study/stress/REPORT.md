# PPM speed study: dropout and realism addendum

27 November 2026 | SIMULATION on GSI Block-8 at nominal 80 m AGL | 100 stochastic trials per reported case

This addendum addresses the eight requested additions. It supersedes using the original 24-flight p95 values as evidence of reliable tail performance and explicitly labels the earlier shrinking-area experiment as local alignment with exact relative motion. It does not validate either instrument in flight. Toroid PPM-200 specifications and noise remain model predictions.

Completed ensembles: 33,600 tracking flights; 4,800 stop-and-go missions plus 2,400 continuous kinematic controls; 1,600 regional acquisition sequences. Every reported case has 100 stochastic trials, drawn from 100 spatial-error realizations on the same 12 route placements. The placements still share one curved path shape. The first 24 spatial fields are reused from the earlier study; new fields have noncolliding seeds.

With sensor-set-2 aiding and 30% lost readings at 60 m/s, median endpoint error is 70 m for Lite and 50 m for the 1 Hz toroid. Acquisition confidence is a separate weakness: the stronger-aiding inside-prior runs declare 13-14 wrong endpoint fixes per 100, depending on instrument. Outside-prior controls also produce accepted fixes. Useful tracking errors therefore do not establish reliable regional acquisition.

The paired Lite-minus-1 Hz median-error difference in that case is 20 m, with a 95% route-bootstrap interval [-3, 34] m. It includes zero: the point estimates do not establish a device winner. This paired interval uses 2,000 route-cluster resamples; full comparisons are in paired_lite_toroid.csv.

## What missing readings do at 60 m/s

| Buffer case | Nominal median / p95 | 30% missing median / p95 | Good readings/km: nominal -> lost |
| --- | --- | --- | --- |
| Lite 0.5 nT | 37 / 83 m | 38 / 98 m | 3.6 -> 2.5 |
| Toroid 0.5 Hz / 6 nT | 32 / 86 m | 32 / 83 m | 8.3 -> 5.9 |
| Toroid 1 Hz / 10 nT | 32 / 75 m | 35 / 81 m | 16.6 -> 11.6 |
| Toroid 2 Hz / 25 nT | 41 / 98 m | 47 / 98 m | 33.3 -> 23.2 |

These are errors at the common 10 km mission deadline, including prediction after the final reading. P95 is an empirical quantile of 100 trials, not a guaranteed bound. Route-cluster bootstrap intervals and coverage accompany the numbers below. Different noise and cadence prevent treating this as a pure spatial-sampling law.

## Remaining limits, first

The study supplies conditional dropout probabilities, not measured PPM-Lite or toroid failure curves. Random 10/30% loss and two spatial blackouts are controlled stresses. Motor interference, vibration, dead-zone loss, thermal behavior and the real frequency estimator are still not modeled from hardware data. Their measured failure statistics are needed to decide the actual flight instrument.

A hundred fields do not remove the narrow route geometry, filter-model errors or particle approximation. The combined adverse case is numerically sensitive. Neither this translation search nor the old 16 km2 alignment test represents full-survey lost-drone recovery with unknown heading.

## 1. Dead-reckoning baselines and stronger aiding errors

Every tracking case includes a no-magnetic-update dead-reckoning trajectory, scored at the same epochs from the same initial position offset. The reference is integrated measured ground displacement, not a separate favorable draw. It is exported alongside every magnetic score. An additional 1 Hz reference export gives full-clock excursions and approximate linearized-Gaussian 95% ellipse coverage; colored-error covariance is checked independently by a direct double sum. This DR ellipse is distinguished from the magnetic filter's weighted 95% radius.

The nominal model retains 0.362 deg constant heading-bias sigma, 0.181 deg heading wander, 0.632% speed-scale sigma and 0.316% scale wander with 1,800 s correlation. The stronger model reuses the original presentation sensor-set-2 settings: 2 deg Gaussian heading bias, 1 deg wander / 300 s, 2% constant ground-speed scale sigma and 0.3 m/s per-axis velocity noise at 1 Hz. The historical approximately 2.3% drift is not forced: it depended on the previous route and distance. Realized drift is reported here.

| Case | Nominal DR / magnetic median | Set-2 DR / magnetic median | Set-2 DR error / distance |
| --- | --- | --- | --- |
| Lite 0.5 nT | 93 / 37 m | 360 / 56 m | 3.60% |
| Toroid 0.5 Hz / 6 nT | 93 / 32 m | 360 / 43 m | 3.60% |
| Toroid 1 Hz / 10 nT | 93 / 32 m | 360 / 46 m | 3.60% |
| Toroid 2 Hz / 25 nT | 93 / 41 m | 360 / 67 m | 3.60% |

Aiding errors now come from a common 1 Hz timeline, integrated then sampled at each instrument epoch. The earlier study used cadence-dependent draws. The new nominal ensemble is therefore the paired reference for this addendum, not a bit-for-bit rerun of the old outputs. The known-position prior is 50 m sigma per axis at mission time zero, so the segment before the first magnetic reading is now included. Reported DR error includes that initial offset; it is not a pure incremental drift measurement. This curve has about 9.57 km net displacement over 10 km, unlike the earlier Z route, so its constant heading/scale errors need not yield the same distance-normalized result.

## 2. Missing readings

Random losses use 10% or 30% Bernoulli masks per attempted reading. The same latent uniforms pair corresponding loss cases. The deterministic blackout removes every reading within +/-250 m of each of two separated maxima of absolute route curvature. These are two 500 m windows, not measured heading-dependent dropouts. Prediction and field covariance continue through missing readings; no zero reading or replacement observation is inserted.

A separate sensor-set-2 plus 30% dropout run isolates missing readings under stronger aiding errors, without the other combined stresses. Scores include valid readings/km, maximum gap without a reading (including start/end gaps), median and p95 position error, nominal-95% radius coverage, time over 200 m error and maximum excursion. The graphs show nominal, 10%, 30% and turn-blackout cases, with the same no-magnetic baseline.

## 3. Rotation error

Use the requested coefficient: delta B = (angular velocity projected onto the field direction) / 15.3 nT, for rates in deg/s. The field is assumed north-pointing with 30 deg inclination; this is a geometry scenario, not an assertion of the inclination throughout India. Roll is about the instantaneous forward axis and yaw about local vertical. Independent 2 s-correlated rate components each have target RMS 5 or 20 deg/s; actual route yaw is also included. The projected term is averaged over the recording interval.

Before recording-window averaging, the projected stochastic RMS ranges roughly 0.16-0.33 nT for 5 deg/s components and 0.65-1.31 nT for 20 deg/s components, depending on heading. These are additions to the stationary noise specification. No gyro correction is supplied. The rate stresses describe sensor-head angular motion on the prescribed translation, not a dynamically consistent aircraft attitude simulation.

## 4. Magnetic model mismatch

| Truth perturbation | What remains nominal in the filter |
| --- | --- |
| Unresolved field amplitude x2 | Spectrum/covariance amplitude and gradient law |
| 10% additive Student-t outliers, df=3, scale 100 nT | Gaussian likelihood; no robust rejection |
| Gradient exponent 0.72 instead of 1.19 | Exponent 1.19 and its local amplitude model |
| No-base daily drift: 20 nT RMS, 1800 s correlation | 1 nT RMS / 600 s daily-error model |

The 0.72 law is normalized to retain the nominal law's global RMS over valid map cells. This isolates the gradient dependence instead of introducing an arbitrary change of units/amplitude. It is motivated by the ground-survey discrepancy, not a validated airborne replacement. The additive outlier distribution and scale are stated stress assumptions, not fitted from these airborne trials.

The combined adverse case uses stronger aiding, 30% lost readings, 20 deg/s rotation, doubled unresolved field, 10% outliers and no-base drift. Its filter knows the aiding grade but retains nominal magnetic-error assumptions. Single factors are separate, so their effects can be distinguished from the combined failure.

## Endpoint errors and confidence at 60 m/s

| Case / stress | Median | p95 [bootstrap interval] | 95% radius coverage |
| --- | --- | --- | --- |
| Lite 0.5 nT / nominal | 37 m | 83 [73, 112] m | 92% |
| Lite 0.5 nT / 30% loss | 38 m | 98 [86, 124] m | 90% |
| Lite 0.5 nT / set 2 | 56 m | 138 [126, 157] m | 90% |
| Lite 0.5 nT / combined | 233 m | 919 [664, 1245] m | 17% |
| Toroid 0.5 Hz / 6 nT / nominal | 32 m | 86 [73, 107] m | 92% |
| Toroid 0.5 Hz / 6 nT / 30% loss | 32 m | 83 [74, 130] m | 92% |
| Toroid 0.5 Hz / 6 nT / set 2 | 43 m | 131 [108, 189] m | 88% |
| Toroid 0.5 Hz / 6 nT / combined | 309 m | 1214 [914, 1683] m | 9% |
| Toroid 1 Hz / 10 nT / nominal | 32 m | 75 [68, 101] m | 92% |
| Toroid 1 Hz / 10 nT / 30% loss | 35 m | 81 [75, 97] m | 93% |
| Toroid 1 Hz / 10 nT / set 2 | 46 m | 114 [97, 167] m | 91% |
| Toroid 1 Hz / 10 nT / combined | 241 m | 990 [794, 1103] m | 10% |
| Toroid 2 Hz / 25 nT / nominal | 41 m | 98 [81, 109] m | 94% |
| Toroid 2 Hz / 25 nT / 30% loss | 47 m | 98 [84, 131] m | 94% |
| Toroid 2 Hz / 25 nT / set 2 | 67 m | 182 [133, 229] m | 90% |
| Toroid 2 Hz / 25 nT / combined | 156 m | 979 [586, 1013] m | 34% |

Intervals use 1,000 bootstrap resamples of the 12 route clusters, keeping all 8-9 realizations of each sampled route together. One hundred trials provide more than the old near-single-extreme p95 estimate, but do not establish a rare failure probability. Bootstrap intervals measure sampling variability under this route population; they do not include unknown hardware failure laws or all particle-filter numerical error.

## 5. Regional acquisition with imperfect relative motion

At 25 m/s, each instrument/aiding/prior case has 100 trials. Search a full 20 x 20 km grid with 50 m spacing: 401 x 401 candidate translations, without coarse candidate pruning. The candidate path is the integrated measured dead-reckoning path, not the true relative path. Heading and scale error are not independently searched; their deformation of the template is a real mismatch. This is a regional translation search, not an operational global lost-start navigator.

Inside controls place the prior center uniformly within +/-8 km of the true start per axis. Outside controls place its east center at +/-12 km and north within +/-5 km, excluding the true start by at least 2 km. Map holes and boundaries remove invalid paths; valid prior area is saved. A declared fix still requires 99% mass within 200 m, innovation fit p>0.001, and confirmation at a subsequent checkpoint at least 500 m later. Any acceptance with an outside-start prior is an exclusion-control failure, even if endpoint error happens to be small.

| Case | Aiding | Inside: declared / wrong | Outside: ever accepted / 100 |
| --- | --- | --- | --- |
| Lite 0.5 nT | nominal | 59 / 0 | 6 |
| Lite 0.5 nT | set2 | 47 / 13 | 3 |
| Toroid 0.5 Hz / 6 nT | nominal | 59 / 0 | 8 |
| Toroid 0.5 Hz / 6 nT | set2 | 50 / 14 | 6 |
| Toroid 1 Hz / 10 nT | nominal | 64 / 0 | 9 |
| Toroid 1 Hz / 10 nT | set2 | 49 / 14 | 7 |
| Toroid 2 Hz / 25 nT | nominal | 61 / 0 | 7 |
| Toroid 2 Hz / 25 nT | set2 | 50 / 14 | 6 |

Declared/wrong above are endpoint classifications; ever-accepted outside controls count any checkpoint. Both are saved. The 50 m grid remains a numerical confidence limit, and posterior coverage is measured explicitly. Zero observed false acceptance, if present, must not be read as zero operational risk: even 0/100 has a nonzero confidence bound.

## 6. When error is scored

The primary tracking endpoint is the common mission deadline, when continuous flight reaches 10 km. It is a predicted state after the last available reading. Separate rows retain the last attempted recording-midpoint state and its availability-time pose. Availability pose is approximately propagated with measured intervening displacement and estimated heading/scale correction; it is not compared against past truth. Radius coverage is for the state epoch where that radius was calculated. Excursions are sampled at scheduled state epochs, not continuously monitored safety bounds. Stop-and-go is scored at the same mission deadline, at its shorter achieved distance.

## 7. Real-time cost of stopping

Each time budget is 10000/requested cruise speed seconds. Start at rest, accelerate and brake at no more than 2 m/s2, and dwell for a complete instrument cycle at each stop. Use a triangular speed profile when spacing is too short to reach cruise speed. No free zero-velocity update is given to the estimator. Daily and aiding errors continue on the real clock through dwell.

Two protocols are compared: common 200 m stop spacing, and each instrument's original cruise-speed-times-cycle spacing. The latter can make faster sensors stop so often that they cover less ground; the common-spacing comparison separates that protocol effect. This is a rotorcraft-style kinematic mission, not a claim that a fixed-wing aircraft can stop.

| At the 60 m/s time budget | Continuous: distance / median error | 200 m stops: distance / median error | Readings: continuous / stops |
| --- | --- | --- | --- |
| Lite 0.5 nT | 9.10 km / 34 m | 1.37 km / 47 m | 36 / 7 |
| Toroid 0.5 Hz / 6 nT | 9.10 km / 35 m | 1.51 km / 49 m | 83 / 8 |
| Toroid 1 Hz / 10 nT | 9.10 km / 30 m | 1.60 km / 53 m | 166 / 8 |
| Toroid 2 Hz / 25 nT | 9.10 km / 40 m | 1.60 km / 58 m | 333 / 9 |

The time budget here is 166.7 s. The already-cruising reference covers 10 km; a separate continuous control with the same 2 m/s2 acceleration from rest covers 9.1 km. This prevents attributing the initial acceleration penalty solely to stopping. Lower error after a shorter trip cannot by itself establish a better mission. The report therefore gives progress, time, peak speed, reading count and localization error together. Mass-dependent vehicle dynamics, hovering energy and instrument endurance are not inferred from this common acceleration assumption.

## 8. Numerical checks and limitations

Checks cover all schedules, full-cycle stationary dwell, process covariance, an independent direct-Gaussian calculation showing that skipped observations are marginalized correctly, common-time aiding pairing, and the exact initial offset of each dead-reckoning reference. Full-result verification checks counts, epochs, dropout nesting, unchanged baselines, and summary arithmetic.

Particle diagnostic, nominal: on six fixed trials, Lite and toroid 1 Hz at 60 m/s, the median absolute endpoint change from 1,536 to 4,096 particles is 2.9 m, with maximum 6.2 m. These subset statistics are diagnostics, not p95 estimates. Trial 4 also has an 8,192-particle check.

Particle diagnostic, drop30: on six fixed trials, Lite and toroid 1 Hz at 60 m/s, the median absolute endpoint change from 1,536 to 4,096 particles is 1.0 m, with maximum 6.9 m. These subset statistics are diagnostics, not p95 estimates. Trial 4 also has an 8,192-particle check.

Particle diagnostic, set2: on six fixed trials, Lite and toroid 1 Hz at 60 m/s, the median absolute endpoint change from 1,536 to 4,096 particles is 3.4 m, with maximum 18.0 m. These subset statistics are diagnostics, not p95 estimates. Trial 4 also has an 8,192-particle check.

Particle diagnostic, set2_drop30: on six fixed trials, Lite and toroid 1 Hz at 60 m/s, the median absolute endpoint change from 1,536 to 4,096 particles is 6.0 m, with maximum 27.9 m. These subset statistics are diagnostics, not p95 estimates. Trial 4 also has an 8,192-particle check.

Particle diagnostic, combined: on six fixed trials, Lite and toroid 1 Hz at 60 m/s, the median absolute endpoint change from 1,536 to 4,096 particles is 64.6 m, with maximum 395.4 m. These subset statistics are diagnostics, not p95 estimates. Trial 4 also has an 8,192-particle check.

The large combined-case sensitivity means its exact tail and ordering are not numerically settled. Nominal and dropout subset stability supports those comparisons more strongly. A failed nominal-model estimator under gross mismatch is still useful evidence of fragility; it is not a physical accuracy floor for all possible estimators.

## Reproduction and files

The implementation is stress.py with stress_kernel.py. STRESS_DECISIONS.md fixes inputs and distinguishes requests from assumptions. The original map/truth cache is read in place; stress/fields.npz stores the 100 paired fields. Tracking and acquisition are resumable by completed trial CSV, written atomically. stress_analysis.py builds all tables and figures; build_stress_report.py builds this PDF using the bundled reportlab runtime.

Commands: run stress.py prepare; then stress.py track --shard k --shards 6 for k=0..5, stress.py acquire --shard k --shards 2 for k=0..1, stress.py drop2 --shards 1, stress.py stops, and stress.py continuous. Use the original orca .venv Python with OPENBLAS_NUM_THREADS=1 and OMP_NUM_THREADS=1. Run check_stress.py and stress_convergence.py for diagnostics, then stress_analysis.py and build_stress_report.py. The shard count affects scheduling only; trial seeds and results do not depend on it.

Raw rows: stress/tracking/trial_*.csv, stress/tracking_set2_dropout/trial_*.csv, stress/acquisition/trial_*.csv, stress/stops/trial_*.csv and stress/continuous_kinematic/trial_*.csv. Summary tables: stress/results/tracking_summary.csv, acquisition_summary.csv, stop_summary.csv and epoch_comparison.csv. dr_reference.py generates the full-clock DR metrics and approximate confidence ellipses; dr_reference_summary.csv reports them. Numeric checks are in checks.json and verification.json. Fields and scripts remain local; source survey data and the separate main project were not modified.

## Source assumptions

Instrument cycle/noise values and requested stress cases come from the user's supplied PPM-Lite Rev A and planned PPM-200 descriptions and review. The Lite head is an estimated 2 kg. Toroid mass is budgeted at 220 g and endurance at 55 minutes; neither is measured or used to infer flight dynamics.

Survey source: ~/Downloads/MAGNETIC/GRIDS/GEOTIFF/TAIL_TMI_GE.tiff, with its survey README. Unresolved-field spectrum and 1.19 calibration: ~/Projects/orca-magnav-drive/flights/src/fl/ and gsi_results/stratified/subres_level.json. The earlier filter already approximated the synthetic spectrum with Matérn covariance; it was not an exact copy of the truth covariance. Sensor-set-2 source: ~/Projects/orca-magnav-drive/present/sensor_model.md, fixed 24 November. The 0.72 law is an intentionally mismatched ground-data stress.

Rotation uses the user-requested rounded coefficient 1 nT per 15.3 deg/s projected rate. The proton frequency-to-field relationship underlying that conversion is described by the Swedish Institute of Space Physics: https://www2.irf.se/Observatory/?chosen=pr..&file=protonmagn.html . No site-derived measured failure rate is assigned to this custom head.

![01_dropouts](figures/01_dropouts.png)

![02_spacing](figures/02_spacing.png)

![03_mismatch](figures/03_mismatch.png)

![04_aiding](figures/04_aiding.png)

![05_stop_and_go](figures/05_stop_and_go.png)

![06_regional_acquisition](figures/06_regional_acquisition.png)

![07_tails_and_epochs](figures/07_tails_and_epochs.png)

![08_dropouts_set2](figures/08_dropouts_set2.png)
