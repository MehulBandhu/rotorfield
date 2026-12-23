# Reproduce the revised study

Set `ORCA_WORKTREE` to the local Orca research checkout.

Outputs are under this directory. The original study and visual audit are preserved.

## Environment

The original study used `$ORCA_WORKTREE/.venv/bin/python` for NumPy, SciPy, Numba, rasterio, pandas, Matplotlib and PIL. Report creation uses ReportLab and pypdf in the bundled runtime. FFmpeg creates the 1080p presentation video. Use one BLAS thread per worker.

Run from the repository root with the study environment active.

1. `python studies/ppm_speed_study/check_continuous.py`
2. `python studies/ppm_speed_study/continuous_study.py prepare`
3. `python studies/ppm_speed_study/continuous_study.py paired`
4. `python studies/ppm_speed_study/continuous_study.py track --shard 0 --shards 4` and repeat for shards 1, 2, 3.
5. `python studies/ppm_speed_study/continuous_study.py regional --shard 0 --shards 4` and repeat for shards 1, 2, 3.
6. `python studies/ppm_speed_study/ppm_waveform.py`
7. `python studies/ppm_speed_study/continuous_extras.py controls`
8. `python studies/ppm_speed_study/continuous_extras.py altitude`
9. `python studies/ppm_speed_study/continuous_extras.py waveform`
10. `python studies/ppm_speed_study/analyze_continuous.py`
11. `python studies/ppm_speed_study/continuous_animation.py`
12. `python studies/ppm_speed_study/verify_continuous.py`
13. `python studies/ppm_speed_study/build_continuous_report.py` using the ReportLab/pypdf environment.
14. `python studies/ppm_speed_study/package_continuous.py`

Existing run files resume by route. Delete or archive affected output directories before changing frozen parameters; never mix model versions. The final causal rerun excludes the quarantined timing-development outputs. A separate early all-buffer-as-signal-noise model is also excluded; it is not the final noise decomposition.

Full regeneration depends on the original GSI raster, prepared map, original stress fields and referenced `fl` modules/calibration files. The archive omits the large native/prepared/upward-continuation map caches. Exact paths and hashes are recorded in provenance. Viewing the report and video is offline and needs none of these dependencies.

## Recorded-data replay

`python studies/ppm_speed_study/replay_navigation_log.py magnetic.csv aiding.csv prior.json new_output.csv --case 0 --particles 65536 --truth truth.csv`

`--truth` is optional and enters only the scorer after navigation. Use a new output path. Case 0 = Lite; 1 = toroid 0.5 Hz; 2 = toroid 1 Hz; 3 = toroid 2 Hz.

- `magnetic.csv`: available_s, record_start_s, record_end_s, field_nt, valid (0/1). Optional sigma_nt.
- `aiding.csv`: time_s, relative_e_m, relative_n_m. This must be the independently computed GNSS-free aided trajectory, not GNSS truth.
- `prior.json`: easting_m, northing_m and exactly one of sigma_m or half_width_m. Coordinates use EPSG:32643.
- `truth.csv`: time_s, easting_m, northing_m, with independent GNSS-quality truth covering the experiment.

All clocks must share a monotonic time origin. Magnetic values must use the same anomaly/background-field reference as the GSI map. Raw total-intensity PPM outputs require background-field preprocessing. The adapter does not supply an Earth-field model or aircraft compensation. Motion parameters remain the explicit generic aided-velocity scenario until calibrated to the actual IMU/aiding system.

## Interpretation

Software verification is distinct from statistical consistency and flight validation. The filter may pass timing/propagation checks and still be overconfident or sensitive to particle support. Model probabilities and confidence triggers are not validated operational fixes. Check coverage, all error tails, particle-count tables and outside-prior controls.

The main evaluation uses scalar buffered-noise observations. Actual reference precession estimates are used only in the separately labeled 32-run waveform-navigation cohort. Relaxation times, phase-error decomposition, quality threshold and Lite PPS-lock reference are model assumptions. Sensor orientation/dead zones, analog/firmware details, denied-area clock holdover, actual IMU behavior and field-data validation remain measurement-dependent.
