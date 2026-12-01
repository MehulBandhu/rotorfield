# Continuous magnetic navigation: preregistered revision

This revision leaves every previous study unchanged. No new performance claim is accepted before evaluation.

## Changes

- A continuous regional Rao-Blackwellized particle filter replaces fixed-translation matching. Its states are current east/north position, heading bias and wander, speed-scale bias, unknown magnetic offset and correlated magnetic discrepancy. Position and heading/scale hypotheses remain coupled throughout the flight. No acquisition-to-tracking switch based on truth.
- The filter receives a prior center, aided displacement and available measurements, never truth positions or truth error draws. A known-start experiment uses a stated external 50 m per-axis prior, separately from a uniform 20 x 20 km regional prior.
- Measurement likelihoods are evaluated only at availability time. Recording-window positions are retrodicted using the same particle's motion parameters. No full-future-path map statistic is used. Correlation propagation uses elapsed time and observed displacement only.
- Multimodal uncertainty is retained in particles; finite particle support is a limitation, checked by particle-count comparisons. No resetting to truth, forced fixes or trimming failed trials.
- No platform magnetic interference is included, as requested. The motion source is the existing larger-error aided-velocity scenario (2-degree heading-bias prior, 1-degree heading wander / 300 s, 2% scale prior and 0.3 m/s velocity noise). It is not a calibrated IMU model.

## Experiments fixed before evaluating results

1. Reproduce the original trial-0 observations and 20 km prior. Compare the new continuous method to the original regional result, for Lite and toroid 1 Hz. Check 32,768 / 65,536 / 131,072 particles; report sensitivity instead of choosing a winning count.
2. Generate 20 development and 100 evaluation routes with a separate fixed seed. Four path families (straight, broad sine, tighter sine, two-frequency curve); rotations and gradient strata are randomized before navigation. Evaluation centers remain at least 8 km from development centers. Routes stay inside the valid survey. Geographic overlap among evaluation routes is disclosed; they are not claimed to be 100 independent terrain samples.
3. Freeze algorithm parameters before evaluation. Run all four buffered sensors at 5, 10, 15, 25, 40, 60 m/s with a known-start prior, nominal independent field errors and a mismatch/dropout scenario. Run regional acquisition at 25 m/s for all four sensors. Regional outside-prior controls are kept separate. Check numerical convergence on predetermined route IDs.
4. Generate independent unresolved spatial fields, survey-line-like leveling errors, temporal drift and white sensor noise. Truth uses a smooth spatial field distinct from the filter's correlation model. Mismatch doubles unresolved field, changes its gradient scaling, adds 10% heavy-tailed outliers, 30% dropouts and stronger temporal drift. Use paired route/error seeds across sensors and speeds.
5. Precession experiment: synthesize a decaying complex baseband signal with integrated time-varying field phase; estimate frequency with an FFT-initialized single-tone least-squares estimator. Calibrate synthetic waveform noise against the supplied buffered stationary reading noise on separate seeds. Test motion, record-window weighting, dropout/fit diagnostics, clock and rotation. The estimator and relaxation times are reference scenarios, not measured firmware or toroid characteristics. Do not silently substitute waveform residuals for a known white error.
6. Add an above-survey-height sensitivity test using upward continuation of the anomaly map. This planar-field approximation is separate from terrain-following altitude validation and is not a license to downward-continue the map.

## Evaluation

Export reading-epoch and availability-epoch/current-position results, dead-reckoning baselines, heading/scale estimates, effective particle count, radial 95% uncertainty, 200 m posterior mass, and innovation diagnostics. Score medians, empirical P95, all failure tails, 95% coverage, false confident fixes, first acquisition and loss/recovery. Confidence is checked on held-out routes, never relabeled as calibrated automatically. Report route-cluster uncertainty where applicable.

## What remains measurement-dependent

Actual IMU/aiding calibration, real PPM firmware estimator, relaxation/noise measurements, hardware-in-loop tests, independent georeferenced field measurements and GNSS-truthed flight validation require user data. Simulation cannot complete those stages. Keep generated parameters explicit; do not claim that this revision is flight-validated.

## Additional evidence audit after locating local records

November PPM0005/0008/0009 ground logs and the older STM32 PPM-01 Rev A source package were located in Downloads. Some later ground-log rows have GPS fixes, outside the GSI map used here. They do not contain synchronized ADC waveforms and IMU/flight truth. Diagnostic aggregates and source hashes are exported; private ground coordinates are not copied into presentation files. Logged fit uncertainty is not an independent accuracy measurement, and zero decay diagnostics are censored/unresolved.

A separate host benchmark executes archived STM32 measure.c DSP with only acquisition/relay/ring I/O stubbed. It is not asserted to be the deployed Pico firmware. The main frozen navigation evaluation remains unchanged. Signal modeling uses the water-specific shielded-proton conversion (NIST CODATA 2022) rather than the free-proton ratio. Current Pico firmware identity, actual IMU/aiding calibration and flight validation remain outstanding.
