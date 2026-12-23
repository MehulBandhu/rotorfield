# Reproduce in the existing study workspace

Run from the repository root. Set `ORCA_WORKTREE` to the local Orca research checkout.

Use `$ORCA_WORKTREE/.venv/bin/python` with OPENBLAS_NUM_THREADS=1, OMP_NUM_THREADS=1 and MPLCONFIGDIR=/private/tmp/ppm_mpl. Native raster and original prepared/height caches are required for simulation. No original study is modified.

1. `python studies/ppm_speed_study/destination_sensitivity.py check`
2. `python studies/ppm_speed_study/destination_sensitivity.py run --shard 0 --shards 8` and shards 1 through 7. Completed mission files are skipped.
3. `python studies/ppm_speed_study/destination_checks.py numerical`
4. `python studies/ppm_speed_study/destination_checks_extended.py` after the first numerical checks.
5. `python studies/ppm_speed_study/destination_checks.py budgets`
6. `python studies/ppm_speed_study/calibrated_destination.py`
7. `python studies/ppm_speed_study/analyze_destination_sensitivity.py`
8. `python studies/ppm_speed_study/build_destination_report.py` in the bundled ReportLab/pypdf environment.
9. Render the final PDF with pdftoppm and visually check all pages.
10. `python studies/ppm_speed_study/package_destination_sensitivity.py`

PLAN.json freezes sources and primary settings. CALIBRATED_PLAN.json freezes calibration-prior companion sources. Verification checks all trials, timing lineage, all 200 baseline B scores against the previous full-mission dataset and numerical-check counts. The source revision recorded in PLAN.json only guards empty score arrays for immediate unsupported-height nonarrivals.

All reported sweeps keep a 20 m estimated-arrival gate, 5 km commanded outbound leg, 25 m/s airspeed, same 100 mission sites and main 4,096 particles. See METHOD.md for definitions, error ranges and uncertainty limits. This is simulation, not an actual flight test or firmware deployment.
