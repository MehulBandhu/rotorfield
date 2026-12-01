# Reproduce in the existing workspace

Science Python: `/Users/mehulbandhu/Projects/orca-magnav-drive/.venv/bin/python`. Set OPENBLAS_NUM_THREADS=1, OMP_NUM_THREADS=1 and MPLCONFIGDIR=/private/tmp/ppm_mpl. Existing native/prepared GSI map and 20/40 m height caches are required for recomputation; omitted from the ZIP.

1. `python ppm_speed_study/ground_study.py check`
2. `python ppm_speed_study/ground_study.py run --shard 0 --shards 8` and shards 1–7. Atomic completed site files are resumed.
3. `python ppm_speed_study/ground_launch_calibration.py --shard 0 --shards 4` and shards 1–3.
4. `python ppm_speed_study/ground_numerical_checks.py --shard 0 --shards 4` and shards 1–3.
5. `python ppm_speed_study/ground_z_route.py --shard 0 --shards 8` and shards 1–7 for the Z-route control.
6. `python ppm_speed_study/ground_high_particle.py --shard 0 --shards 8` and shards 1–7 for the higher-count diagnostic.
7. `python ppm_speed_study/analyze_ground_study.py`
8. `python ppm_speed_study/build_ground_report.py` with the bundled ReportLab/pypdf Python.
9. Render PDF pages with pdftoppm and visually inspect every page.
10. `python ppm_speed_study/package_ground_study.py`

The main source/route configuration is frozen in PLAN.json. Launch conditioning and numerical-check source hashes are frozen in their respective subfolders. Previous studies are not modified. All models, statuses, metric definitions, noise timing and hardware limitations are described in METHOD.md.
