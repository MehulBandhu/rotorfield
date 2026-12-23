# Replaying the field-use scenario

The simulated aircraft receives a GNSS fix at the start of cruise. It then steers towards the waypoints using its estimated position, with airspeed, heading, pressure altitude and wind estimates. PPM readings arrive after the simulated measurement and processing delay. There are no further GNSS or base-station updates.

## Reproduction

Set `ORCA_WORKTREE` to the local research checkout and activate its Python environment. Each worker used `OPENBLAS_NUM_THREADS=1` and `OMP_NUM_THREADS=1`. Reruns require the native survey, prepared map and original `fl` modules and calibration files. The report uses ReportLab and pypdf. The film uses FFmpeg.

Run these commands from the repository root.

1. `python studies/ppm_speed_study/check_field_operation.py`
2. `python studies/ppm_speed_study/field_operation.py run --shard 0 --shards 8` and shards 1 through 7.
3. `python studies/ppm_speed_study/field_convergence.py`
4. `python studies/ppm_speed_study/analyze_field_operation.py`
5. `python studies/ppm_speed_study/verify_field_operation.py`
6. `python studies/ppm_speed_study/field_animation.py`
7. `python studies/ppm_speed_study/build_field_report.py` in the ReportLab/pypdf environment.
8. `python studies/ppm_speed_study/package_field_operation.py`

## Scoring

All instruments, speeds and profiles share mission IDs 1000–1099. IDs 0–5 are benchmarks and 2000–2003 are numerical checks. The film follows the first fixed evaluation flight. The reported figures exclude development runs in `before_bandlimit_fix/`.

- For each flight we sampled position error every 0.1 s and took the median. Typical error is the median of those 100 flight medians.
- Destination miss is the true distance from the goal when the estimator declares arrival.
- Home miss is the distance from the actual starting point when the estimator declares a return. It includes uncertainty in the first fix.
- Success requires both arrivals within tolerance. A missed arrival counts as a failure and has no finite error bound in the 95th percentile calculation.
- We checked probability coverage at the same 1 Hz updates across cases.

The model omits aircraft interference. The 10°/h gyro case is a reference. The 100°/h case adds field mismatch and dropouts at assumed rates. We haven’t validated the airframe, IMU, mount, Pico receiver or terrain following in flight. Six-degree-of-freedom dynamics and real-time processor load remain untested.
