# PPM speed study on the GSI magnetic map

27 November 2026 | SIMULATION | Nominal 80 m above ground | Preliminary hardware-feasibility screen

Both instruments can support useful position tracking in these simulated conditions. Speed alone did not cause a collapse between 5 and 60 m/s. The toroid at 2 Hz was not automatically better: its higher predicted noise often outweighed the additional readings. This is conditional on successful frequency extraction and speed-aided dead reckoning; it is not a moving-instrument validation.

At 60 m/s, after approximately 10 km, buffer-case PPM-Lite had 36 m median error and 58 m 95th-percentile error. The 1 Hz toroid had 39 m and 68 m; the 2 Hz toroid had 46 m and 104 m. These percentiles describe 24 simulated flights per case, not guaranteed error bounds.

## The limits that matter most

1. The toroid has not been wound. All toroid noise, cycle performance and motion tolerance are model values. PPM-Lite noise is measured in the supplied stationary tests; accepted readings during motion are assumed here.

2. Long recording windows can lose coherent amplitude on the strongest route at high speed. The navigation simulator does not invent a failure/dropout law from that diagnostic. Its high-speed results are optimistic wherever the real frequency estimator fails.

3. The acquisition benchmark knows relative motion exactly and starts within a 4 x 4 km prior. It does not establish recovery from a whole-survey lost start. Its coarse 50 m posterior cells substantially understate uncertainty; the finer-grid check is reported separately.

4. Particle counts affect an ambiguous tracking case. Treat small differences between instruments as unresolved. There are only 12 distinct routes, two spatial realizations per route; the routes are a screening sample rather than a map-wide performance guarantee.

5. Platform interference is excluded as requested. Unknown heading dependence, orientation dead zones, frequency-estimator failures, altitude errors and airframe dynamics are not validated by these runs. All runs assume a functioning base-station correction unless explicitly marked otherwise.

## What was run

1,296 tracking flights: 12 smooth 10 km routes x 2 spatial truth realizations x 6 speeds x 9 sensor cases. Acquisition: 288 normal sequences plus 48 shuffled controls. Additional checks: 120 tracking sensitivities, 36 acquisition grid-resolution runs and 7 higher-particle tracking runs. Every navigation reading is simulated; the reference map itself is real survey data.

## Instrument assumptions and speed geometry

The 2 kg PPM-Lite head is an estimate, not a weighed measurement. The toroid is the planned PPM-200 toroid head described by the user: budget 220 g total and 55 minutes instrument endurance. Mass, battery endurance and airframe load do not enter the magnetic-error model.

| Case | Period / polarize / record (s) | Expected / buffer RMS (nT) |
| --- | --- | --- |
| PPM-Lite Rev A | 4.60 / 3.00 / 1.00 | 0.1-0.3 / 0.5 |
| Toroid 0.5 Hz | 2.00 / 0.90 / 1.10 | 0.6-4 / 6 |
| Toroid 1 Hz | 1.00 / 0.45 / 0.55 | 1-6 / 10 |
| Toroid 2 Hz | 0.50 / 0.225 / 0.275 | 3-16 / 25 |

The user authorized choosing timing splits at 0.5 and 2 Hz. The splits scale the supplied 1 Hz ratio and are engineering assumptions, not a measured relaxation-time optimization. The noise table is accepted independently; the timing splits do not prove those noise levels can be achieved. Main expected cases use the upper end of the supplied expected range. A separate 1 Hz / 1 nT case tests its optimistic end. Noise is interpreted as Gaussian standard deviation per accepted reading.

| Case | Spacing at 15 / 25 / 60 m/s (m) | Travel during record at 60 m/s |
| --- | --- | --- |
| PPM-Lite | 69 / 115 / 276 | 60 m |
| Toroid 0.5 Hz | 30 / 50 / 120 | 66 m |
| Toroid 1 Hz | 15 / 25 / 60 | 33 m |
| Toroid 2 Hz | 7.5 / 12.5 / 30 | 16.5 m |

## A four-second cycle is not a four-second field average

Only the recording interval is averaged. The forward model integrates the field along the moving sensor path with nine-point Gaussian quadrature. Polarization is dead time. The first reading occurs only after the first polarization/record cycle; no free magnetic fix is given at takeoff.

The effective timestamp is the recording midpoint. PPM-Lite has an assumed 0.6 s processing interval after its 1 s record, giving a midpoint-to-availability delay of 1.1 s. At 60 m/s an uncorrected availability timestamp therefore creates a 66 m along-track offset. Corresponding offsets are 33 m at toroid 0.5 Hz, 16.5 m at 1 Hz and 8.25 m at 2 Hz. These are timing offsets, not random sensor noise.

Navigation error is scored at the measurement epoch. An onboard implementation must update the delayed state and propagate it to the present using its motion estimate. The actual FID estimator may weight early signal more heavily, changing the effective timestamp; raw-FID tests are needed to measure that weight.

## Tracking results: known start and imperfect motion aiding

The start has 50 m uncertainty per axis. The particle filter estimates position, heading bias and speed scale, and marginalizes a constant field offset, spatially correlated survey error and temporal variation. The aiding model is the prior study's nominal 1% speed-aided dead reckoning, not unaided MEMS inertial navigation. The position-estimate filter uses 1,536 particles; sensitive cases were checked at higher counts.

| Case / buffer noise | Speed | Median error | 95th percentile | 95% radius coverage |
| --- | --- | --- | --- | --- |
| Lite / 0.5 nT | 15 m/s | 28 m | 60 m | 96% |
| Lite / 0.5 nT | 25 m/s | 26 m | 55 m | 92% |
| Lite / 0.5 nT | 60 m/s | 36 m | 58 m | 100% |
| Toroid 0.5 Hz / 6 nT | 15 m/s | 36 m | 58 m | 100% |
| Toroid 0.5 Hz / 6 nT | 25 m/s | 30 m | 65 m | 96% |
| Toroid 0.5 Hz / 6 nT | 60 m/s | 27 m | 73 m | 96% |
| Toroid 1 Hz / 10 nT | 15 m/s | 26 m | 57 m | 96% |
| Toroid 1 Hz / 10 nT | 25 m/s | 28 m | 63 m | 100% |
| Toroid 1 Hz / 10 nT | 60 m/s | 39 m | 68 m | 92% |
| Toroid 2 Hz / 25 nT | 15 m/s | 39 m | 78 m | 88% |
| Toroid 2 Hz / 25 nT | 25 m/s | 37 m | 53 m | 100% |
| Toroid 2 Hz / 25 nT | 60 m/s | 46 m | 104 m | 92% |

The endpoint is the last available reading before the 10 km route ends; different cadences therefore stop at slightly different distances. Intermediate checkpoints use the first reading at or after each requested distance, with actual distance recorded in the CSV. A 95th percentile of endpoint errors is different from a 95% posterior radius or the worst excursion during a flight.

For the 60 m/s buffer cases, dead reckoning alone had median endpoint error 94 m on Lite's trials and 94 m on the 1 Hz toroid trials, versus 36 and 39 m after magnetic updates. This comparison uses each case's own motion-aiding draws, so it measures the benefit of the magnetic updates within that case.

The median curves are not monotonic in speed. Different speeds change temporal drift, sample spacing and cadence-dependent motion-aiding draws. They share the same routes and spatial fields, but not an identical continuous dead-reckoning realization. Route-bootstrap uncertainty is shown for the medians; a single clean speed-error power law is not established.

For the 1 Hz toroid at 60 m/s, reducing assumed noise from 10 to 1 nT changed median error from 39 to 34 m. For Lite, increasing noise from 0.3 to 0.5 nT changed it from 35 to 36 m. Survey mismatch and motion estimation often limit the result before the sub-nT noise floor does.

Confidence coverage varies across conditions. It must be calibrated with substantially more independent routes and measured moving-sensor data before reporting operational probabilities. No threshold or filter parameter was tuned to make these final trials pass.

## Acquisition: more points usually shrink the possible region

Each sequence starts with a uniform prior over a 4 x 4 km square. Candidate tracks are translations of the known true relative path. The search integrates a correlated-noise likelihood and an unknown constant field offset, rather than treating nearby readings as independent. This is an optimistic pattern-matching benchmark, separate from the imperfect-motion tracking experiment.

A declared fix needs 99% probability within 200 m of the maximum-posterior cell, a cumulative innovation goodness-of-fit p-value above 0.001 and agreement at the next checkpoint. Checkpoints are at 0.5, 1, 2, 3, 5, 7.5 and 10 km. A correct declared fix is within 200 m of truth. The 200 m confirmation criterion differs from the older study's 1 km criterion.

| Case | Speed | Correct at endpoint | Wrong at endpoint | No current fix | Median 95% area |
| --- | --- | --- | --- | --- | --- |
| Lite 0.3 nT | 15 m/s | 11/12 | 0 | 1 | 0.0075 km2 |
| Lite 0.3 nT | 25 m/s | 11/12 | 0 | 1 | 0.0075 km2 |
| Lite 0.3 nT | 60 m/s | 9/12 | 0 | 3 | 0.0100 km2 |
| Toroid 1 Hz / 10 nT | 15 m/s | 11/12 | 0 | 1 | 0.0075 km2 |
| Toroid 1 Hz / 10 nT | 25 m/s | 11/12 | 0 | 1 | 0.0063 km2 |
| Toroid 1 Hz / 10 nT | 60 m/s | 10/12 | 0 | 2 | 0.0088 km2 |
| Toroid 2 Hz / 25 nT | 15 m/s | 10/12 | 0 | 2 | 0.0100 km2 |
| Toroid 2 Hz / 25 nT | 25 m/s | 10/12 | 0 | 2 | 0.0100 km2 |
| Toroid 2 Hz / 25 nT | 60 m/s | 7/12 | 0 | 5 | 0.0112 km2 |

These are endpoint classifications, not a claim that an earlier declared fix stays valid forever. First-fix distances are saved per sequence. None of the 48 shuffled controls declared a fix at any checkpoint. This small control set does not establish a very low operational false-fix probability.

The 50 m posterior grid is a major numerical limit: endpoint HPD coverage is only about 42-75% across cases despite the nominal 95% label. On six fixed routes at 25 m/s, using 12.5 m cells instead of 50 m reduced median endpoint error from 44 to 18 m for Lite and from 36 to 20 m for toroid 1 Hz / 10 nT. Coverage rose from 2/6 to 5/6 for each. Six trials cannot establish 95% calibration. The coarse area curves show narrowing, but their final area values are not trustworthy confidence guarantees.

A shifted reference map is not a useful rejection control here: with unknown starting position, the same shift can be explained exactly by a different position. Shuffled readings test loss of trajectory structure. Reference-map registration and a completely wrong map need separate field-validation tests.

## Motion during recording: the part that still needs hardware

| At 60 m/s | Average-midpoint RMS | Early-weight proxy RMS | Worst-route chirp fraction |
| --- | --- | --- | --- |
| PPM-Lite | 0.35 nT | 1.52 nT | 14% |
| Toroid 0.5 Hz | 0.41 nT | 1.66 nT | 18% |
| Toroid 1 Hz | 0.12 nT | 0.84 nT | 0% |
| Toroid 2 Hz | 0.04 nT | 0.42 nT | 0% |

The first two columns are median route RMS values, not worst cases. For Lite the worst route reaches 1.26 nT RMS average-midpoint difference and 4.72 nT for the early-weighting proxy. Early weighting uses an assumed exponential amplitude weight with a decay time equal to half the recording window; it is not a measured estimator response.

The chirp diagnostic integrates proton phase, fits one constant frequency and calculates remaining coherent amplitude. The final column counts densely tested windows on the worst route with coherence below 0.9. That threshold is diagnostic only: it does not imply a known failure probability. Lite reaches about 14% of windows and the long-record 0.5 Hz toroid about 18% on that route at 60 m/s. No tested 1 or 2 Hz toroid window crossed that diagnostic threshold. Frequency extraction, signal decay, sample-volume gradients and signal-to-noise together determine whether the real reading survives.

Speed through a gradient changes the field over time; it is not the same as field variation across the sensor volume. The quoted toroid 400 nT/m gradient tolerance is not a demonstrated limit for a moving frequency estimator. The Lite bottle separation and spatial response are not known well enough to compute head dephasing.

These routes turn gently. The supplied rotation coefficient, applied as a worst-axis yaw projection, gives at most 0.063 nT at 60 m/s here. The supplied 2-4 nT roll-in transient is not exercised by this path geometry, and the claimed 0.01 nT gyro-corrected residual is not hardware-validated by this study.

## Why 2 Hz does not automatically win

At fixed distance, independent white-noise information scales roughly as sample count divided by variance. For equal gradients, the white-noise contribution to position uncertainty is proportional to sigma times the square root of speed times period, divided by path length under the square root. The supplied expected upper-end sigma*sqrt(period) is 0.64 for Lite, 5.66 for toroid 0.5 Hz, 6 for 1 Hz and 11.31 for 2 Hz, in nT sqrt(s). Spatially correlated map error prevents indefinite square-root-of-reading-count gains. The shorter 2 Hz record is better for temporal variation, but the noise tradeoff can still make navigation worse.

## Model details, checks and what the result supports

Map: native 37.5 m GeoTIFF cells, GSI Block-8, UTM zone 43N. Survey metadata: nominal 80 m AGL, 300 m flight lines, 3 km tie lines. Both simulated flight and map stay at nominal survey height. The core field is assumed removed exactly; no altitude error or continuation is added.

Unresolved truth: reuse the previous study's measured GSI spectrum and plane-wave generator with 1,024 waves, calibration multiplier 0.4473538268, local gradient exponent 1.19, saturation 626.305 nT/km and normalization 632.0378. Each trial holds one fixed spatial field, reused across speeds and sensor cases. Independent 2 nT levelling error is also spatial. The estimator uses the earlier fitted Matern-3/2 approximation, with 127.255 m unresolved-field length and 500 m levelling length. It does not know the actual truth realization.

A residual daily-variation scenario of 1 nT RMS / 600 s correlation represents base-station correction. The no-base sensitivity uses 20 nT / 1,800 s. Both are chosen scenarios; the estimator knows their statistical scale. A 100 nT unknown constant offset is marginalized, so small constant clock offsets do not directly become position errors. Unknown time-varying heading and absolute errors remain unmeasured.

Numerical checks: bilinear interpolation and units, positive process covariance, stationary Matern covariance, quadrature normalization and a sequential Kalman likelihood checked against direct multivariate Gaussian marginalization. The map contains explicit holes; candidate tracks outside valid cells get no support. Source hashes and package versions are saved. Figures use fixed routes rather than selected best-looking outcomes.

Sensitivity results: replacing record averages by instantaneous midpoint readings had relatively small navigation effects on the tested subset; that does not test actual FID failures. Halving particle roughening changed most results little. Increasing particles exposed an ambiguous route: toroid 1 Hz / 10 nT at 15 m/s ended at about 46, 8, 21 and 32 m error with 1,536, 4,096, 8,192 and 16,384 particles respectively. Consequently small rankings and a single representative estimate are not numerically settled.

The anomaly-only tuning check stayed within an initially centered +/-850 nT Lite window and +/-4,500 nT toroid window on the selected routes; this is not a full-field tuning validation because the core field is removed in the navigation simulation. Orientation dropouts and off-tune behavior are not simulated. The toroid 5 Hz case was omitted because its supplied noise was already marked unusable.

## Practical interpretation

PPM-Lite is not ruled out by its 4.6 s cadence on this map: even at 60 m/s, 276 m spacing left useful sequence information over 10 km in the accepted-reading model. The planned 1 Hz toroid is a credible candidate for a much lighter instrument, with a shorter record than Lite and less predicted noise than 2 Hz. These simulations do not establish that it is more accurate than Lite, nor a universal maximum usable speed.

The first informative experiment remains winding the toroid and operating it from the Lite board at 1 Hz. Save raw FIDs, frequency estimates, quality flags and exact polarization/record/availability times. Measure static noise versus orientation, then impose controlled field ramps covering the simulated field-change rates. Establish the effective timestamp and the frequency estimator's bias/failure curve before rerunning with a measured moving-sensor likelihood. Obtain real motion aiding and actual roll profiles before claiming onboard navigation accuracy.

## Files and reproduction

study.py prepares the inputs and runs tracking, acquisition, motion diagnostics and sensitivities. grid_check.py runs the resolution check. analyze.py creates seven figures and tables. build_report.py builds this report. DECISIONS.md records assumptions fixed before results; the paragraph below records follow-up checks without treating them as new confirmatory data.

Follow-up checks were prompted by observed overconfidence and particle sensitivity: posterior cells 25 and 12.5 m, and particle counts 8,192 and 16,384. They diagnose numerical limits; acceptance thresholds and headline ensemble settings were not retuned. Their same-route results are not an independent validation set.

Run the existing environment: /Users/mehulbandhu/Projects/orca-magnav-drive/.venv/bin/python ppm_speed_study/study.py --stage all. Set OPENBLAS_NUM_THREADS=1 and OMP_NUM_THREADS=1. Then run grid_check.py, extra_checks.py and analyze.py. Use the Codex bundled Python for build_report.py because it includes reportlab and pypdf. The additional particle-convergence and route/tuning/provenance exports are saved CSV/JSON diagnostics; their parameter choices and seeds are documented in DECISIONS.md.

Saved results include tracking.csv (every scored checkpoint), traces.csv (fixed example flights), acquisition.csv (every search checkpoint), posteriors.npz (fixed route posterior maps), motion.csv, sensitivity.csv, grid_sensitivity.csv, particle_convergence.csv, routes.csv, tuning.csv, rotation.csv, paired_comparisons.csv, metadata.json and provenance.json. prepared.npz is a cached map/truth input and is excluded from git. The original survey and previous project were read in place and left unchanged.

## Sources and attribution

Primary instrument inputs: user-supplied PPM-Lite Rev A and planned toroid PPM-200 capability/noise tables in this chat. Toroid predictions are not independently verified. The 2 kg Lite head estimate supersedes the older 1 kg figure.

Survey: /Users/mehulbandhu/Downloads/MAGNETIC/GRIDS/GEOTIFF/TAIL_TMI_GE.tiff and /Users/mehulbandhu/Downloads/MAGNETIC/DATABASE/XYZ/README_MAG.txt. Method index: /Users/mehulbandhu/Downloads/Magnetic navigation studies method and file locations.md. Existing model: /Users/mehulbandhu/Projects/orca-magnav-drive/flights/src/fl/, and gsi_results/stratified/subres_level.json. Exact source hashes are in results/provenance.json.

GEM Systems, "GEM's Proton Precession Magnetometer": https://www.gemsys.ca/all/magnetometers/gems-proton-precession-magnetometer/ . Manufacturer description supporting the polarization-then-frequency-measurement sequence; it does not validate this custom sensor.

M. E. Limes et al., "Frequency-dependent amplitude correction to free-precession scalar magnetometers" (2024): https://arxiv.org/abs/2410.18224 . This concerns atomic free-precession sensors, not this proton head; it supports treating estimator temporal response as a separate issue rather than transferring its quantitative losses to the PPM.

## Graphs

![01_error_vs_speed](figures/01_error_vs_speed.png)

![02_tracking_reliability](figures/02_tracking_reliability.png)

![03_posterior_narrowing](figures/03_posterior_narrowing.png)

![04_motion_and_timing](figures/04_motion_and_timing.png)

![05_posterior_maps](figures/05_posterior_maps.png)

![06_rate_noise_tradeoff](figures/06_rate_noise_tradeoff.png)

![07_fid_coherence](figures/07_fid_coherence.png)
