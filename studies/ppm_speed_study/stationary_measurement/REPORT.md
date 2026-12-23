# Stationary-measurement comparison

We simulated the survey at a nominal height of 80 m above GSI Block 8 on 27 November 2026.

What changes if the sensor stays still during each measurement? We replaced the average over the moving window with the field at a single point. Sensor noise, map mismatch, levelling error, residual daily variation, unknown constant offset and dead-reckoning errors remain. Observation count, cadence, sample locations, noise draws and filter seeds match the moving-window baseline.

The complete ensemble contains 1,296 new tracking flights and 336 new acquisition/control sequences, paired with the prior runs. The input checks confirm identical times, positions and aiding inputs, and verify that the only reading change is the point field minus its moving-window average.

## Comparison at 60 m/s after approximately 10 km

| Buffer case | Moving median (m) | Stationary median (m) | Moving p95 (m) | Stationary p95 (m) |
| --- | --- | --- | --- | --- |
| Lite 0.5 nT / 4.6 s | 36.4 | 36.3 | 58.1 | 57.7 |
| Toroid 0.5 Hz / 6 nT | 27.2 | 26.6 | 73.3 | 74.0 |
| Toroid 1 Hz / 10 nT | 38.8 | 41.7 | 67.8 | 66.7 |
| Toroid 2 Hz / 25 nT | 46.1 | 45.4 | 103.6 | 81.7 |

The tables contain 24 tracking trials per sensor/speed case. Endpoint p95 is the 95th percentile across trials; it is not a guaranteed bound or the filter's reported confidence radius.

Across all nine sensor-noise cases and six speeds, the largest absolute paired mean endpoint-error change is 4.47 m. The full signed changes and bootstrap intervals are in results/comparison_summary.csv. Small individual changes should be read alongside the earlier particle-count sensitivity; retaining the same seed does not prevent resampling trajectories from diverging after a slightly changed observation.

The 2 Hz buffer case at 60 m/s has an apparently larger change in the endpoint p95 than in its median. With only 24 flights, that tail statistic is driven by a small number of trials; its paired mean change is only about -1 m. Bootstrap intervals for the p95 difference are saved separately. Do not interpret the tail change as a precisely established physical benefit of stopping.

## What this comparison can establish

The original navigation likelihood compared an instantaneous map prediction with a reading averaged over the recording path. This experiment removes that mismatch. It also replaces the moving average of the unresolved spatial field with its value at the stationary point; the underlying error field itself is unchanged. Removing averaging can expose more small-scale map mismatch, so stationary readings need not improve every trial.

At 60 m/s, the earlier dense-window diagnostics found median route RMS differences between a moving-window average and a midpoint field of about 0.35 nT for Lite, 0.41 nT for toroid 0.5 Hz, 0.12 nT for 1 Hz and 0.04 nT for 2 Hz. The largest route RMS for Lite was 1.26 nT. These quantify only the averaging effect removed here, not the entire error of a real moving instrument.

The prior simulation already assumed successful frequency extraction. It did not turn chirp, FID amplitude loss, sample-volume dephasing or roll transients into failed or biased readings. This new comparison therefore cannot quantify the real-world improvement from eliminating those unmodeled motion effects. With the head stationary those motion effects are absent by assumption.

## How to interpret the stops

Stops are idealized to take zero time. The original schedule of measurement epochs and between-reading progress is retained. The model adds no deceleration, acceleration, dwell time, endurance cost or extra motion-aiding information from knowing the vehicle is stopped. A real stop-and-go mission would take longer and alter daily drift and dead-reckoning statistics. Those mission changes were deliberately excluded to keep the rest of the errors the same.

## Matching confidence and limits

The acquisition comparison keeps the same 4 x 4 km prior, exact relative path and 50 m grid. Its regions remain model probabilities rather than calibrated physical confidence; the previous coarse-grid overconfidence is not repaired by stopping. Shuffled controls declared 0 fixes across all tested checkpoints. There are 48 shuffled sequences, which is insufficient to establish an operational false-fix rate.

The start for tracking still has 50 m uncertainty per axis, with the nominal 1% speed-aided motion model. Platform interference remains excluded. The toroid remains unbuilt and all toroid noise figures remain predictions. The same 1,536-particle approximation is used on both sides, retaining the original numerical limitations.

## Files and reproduction

Run stationary.py track and stationary.py acquire using the existing orca project Python, with OPENBLAS_NUM_THREADS=1 and OMP_NUM_THREADS=1. Then run analyze_stationary.py. Results are isolated in stationary_measurement/; the original saved results and report are unchanged. Pairing assumptions are in ASSUMPTIONS.md. Paired CSV files retain each old and new trial for inspection.

## Local figures

[analyze_stationary.py](../analyze_stationary.py) writes these plots beside this report when run with the study data.

- Stationary and moving readings (`figures/01_stationary_vs_moving.png`)
- Changes on matched flights (`figures/02_paired_changes.png`)
- Changes in search area (`figures/03_narrowing_comparison.png`)
