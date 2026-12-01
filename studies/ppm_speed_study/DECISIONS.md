# PPM speed study: assumptions fixed before results

2026-11-27. All navigation results are simulations on the real GSI Block-8 map, at its nominal 80 m AGL. No platform, motor, ESC, battery, or unmeasured heading error is added. This isolates speed, cadence, recording-window effects, sensor noise, map mismatch and dead reckoning.

## Instruments

User-supplied noise values are interpreted as one-standard-deviation independent noise per accepted reading, not spectral noise density. This interpretation requires confirmation by hardware measurements. PPM-Lite's measured stationary noise does not establish its moving performance. Toroid parameters are entirely predictions.

Lite: period 4.6 s, polarization 3 s, record 1 s, remaining 0.6 s assigned to processing. Toroid 1 Hz: polarization 0.45 s, record 0.55 s. User authorized choosing the other timings: 0.5 Hz uses 0.90/1.10 s, 2 Hz uses 0.225/0.275 s. These proportional splits are feasible timing budgets, not verified relaxation/SNR designs. Supplied per-rate noise ranges are retained without claiming that this split achieves them. No 5 Hz navigation study.

Main noise cases: Lite 0.3 and 0.5 nT; toroid 0.5 Hz 4 and 6 nT; toroid 1 Hz 1, 6 and 10 nT; toroid 2 Hz 16 and 25 nT. The 1 nT case illustrates the optimistic end; buffer cases are conservative engineering scenarios, not confidence limits.

Lite's stated 0.1 nT sample-shape term is treated as already represented in its measured per-reading noise, rather than added a second time. Small constant clock offsets are absorbed by the estimated constant field offset. Time-varying clock/heading drift is not inferred from the unmeasured specifications.

## Forward model and timing

Each reading is a uniform phase-accumulation field average over the RECORD interval, sampled by nine-point Gauss-Legendre quadrature along the moving path. Polarization is dead time, not field averaging. Readings are timestamped at the record midpoint; filter epochs refer to that time. A deployed system must process delayed observations and propagate to the present. First record midpoint is polarization + record/2; subsequent midpoints are one period apart. Availability is the end of the cycle. There is no initial t=0 magnetic reading.

This is an ideal frequency-extraction model. Actual FID decay, zero-crossing/FFT/phase-fit algorithms, dead-zone dropouts, loss of lock under chirp, and sample-volume dephasing are not measured. A separate constant-frequency coherence calculation diagnoses motion-induced chirp; it is not converted into an invented dropout probability. Forward-model sensitivity compares record averages with instantaneous midpoint samples. No arbitrary noise proportional to speed is added.

## Map and error

Read the supplied GeoTIFF in place at its native 37.5 m cells, UTM zone 43N. No upward/downward continuation: both flight and map are nominally 80 m AGL. Core field is treated as removed exactly. No altitude uncertainty is added in this speed-isolation experiment.

Reuse the previous study's measured unresolved-field spectrum (fl.gsi_sim.GSISpectra), spectral plane-wave generator, calibration level 0.4473538268, gradient exponent 1.19, saturation 626.305 nT/km and normalization 632.0378. Unmapped truth is a fixed spatial field per route/repetition, scaled by local smoothed map gradient. Add an independent 2 nT spatial levelling field. Map mismatch is not independent sample noise. The estimator uses the previous study's fitted Matern-3/2 approximation, 127.255 m length for unresolved field and 500 m for levelling. Baseline residual diurnal error assumes a base station: 1 nT RMS, 600 s correlation (chosen scenario, not a measurement). Unknown constant field offset has 100 nT prior uncertainty and is estimated, absorbing clock bias. No-base sensitivity uses 20 nT RMS, 1800 s correlation.

## Navigation and scoring

Tracking uses a Rao-Blackwellized particle filter: position, heading bias and speed scale are sampled; constant field offset, two correlated field states and temporal drift are marginalized by a small Kalman filter. Reuse the old 1% nominal speed-aided dead-reckoning model; this is an explicit assumption about aiding, not unaided MEMS inertial performance. Known-start uncertainty: 50 m standard deviation per axis. Scores: position error, 95% radius, empirical radius coverage, share over 200 m and error versus distance. No certification or globally lost-start success claim follows from tracking.

Acquisition separately evaluates the posterior over a uniform 4 x 4 km starting-position square on 50 m cells. Relative trajectory is known exactly for this benchmark, making it optimistic versus a lost flight with odometry errors. It uses all available readings and the correlated-noise model, and reports 95% area, errors, correct/wrong/no declared fixes. A declared fix requires 99% mass within 200 m of the MAP cell, a cumulative innovation chi-square p-value above 0.001, and agreement within 200 m in a second consecutive checkpoint at least 500 m later. This is a study-specific rule, stricter spatially than the earlier 1 km rule. Cell quantization limits precision; tracking provides continuous estimates. Shuffled-reading controls test false confidence; a spatially shifted map would be indistinguishable from a shifted position in this unknown-start benchmark and is therefore not a valid rejection control.

Speeds: 5, 10, 15, 25, 40, 60 m/s. Route length: 10 km. Routes are smooth curves with gentle turns, kept inside valid map cells with a margin. Fixed route selection and random seeds are saved. Equal-distance comparisons answer the navigation question; equal-reading and time views expose the different tradeoffs. Longer flight time at lower speed also changes temporal drift. These runs do not optimize routes or tune thresholds on final outcomes.

## Expected outcomes (before running)

1. More frequent but noisier toroid readings may outperform Lite at high speed; the crossover is not assumed.
2. Spatially correlated survey mismatch should often dominate sub-nT sensor improvements.
3. Correct midpoint timestamps should remove first-order speed-times-latency errors; a record average differs from its midpoint sample mainly through curvature in the field along the path.
4. The posterior can become narrow at an incorrect location; confidence coverage and controls must be shown alongside region size.
5. Straight or weak-gradient tracks can leave cross-track ambiguity even with many readings.

## Follow-up diagnostics (after initial outcomes; not tuning)

The main tracking ensemble used 1,536 particles and acquisition used 50 m cells. Observed coarse-grid overconfidence prompted the grid_check.py comparison at 50, 25 and 12.5 m on routes 0-5, 25 m/s, Lite 0.3 nT and toroid 1 Hz / 10 nT. Acquisition acceptance thresholds were not changed. Particle sensitivity prompted extra_checks.py: routes 0-5, toroid 1 Hz / 10 nT at 15 m/s, 8,192 particles, plus route 4 at 16,384. The same seeds remain 8000 + 100*route + speed. These diagnose limitations and do not constitute independent validation. Results are reported rather than selecting a favorable count.

Motion-aiding draws follow the same distribution at each sensor cadence, but are not a common continuous-time realization. Routes and spatial truth are shared. Small differences between sensors therefore include finite Monte Carlo variation in aiding errors as well as reading noise. Route-bootstrap intervals resample both repetitions together; their 12 independent clusters are a limited sample.

The first scored tracking state is the first record midpoint, with a 50 m per-axis prior there. No initial no-reading dead-reckoning segment or real-time delayed-update error is scored. Intermediate distance checkpoints use the next reading; endpoint uses the last complete cycle. The saved actual_km fields expose that cadence difference.

Tuning checks use only the modeled anomaly plus spatial mismatch, not full-field bandpass performance. Yaw rotation is a separate diagnostic from the supplied 0.065 nT/(deg/s), with the full yaw rate used as a worst-axis bound; it is not added as a claimed measured heading error. Strong roll-in transients are outside the gentle path geometry. No claim that model-predicted coherence below 0.9 implies a measured dropout is made.
