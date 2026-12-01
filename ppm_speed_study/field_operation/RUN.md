# Field-use scenario

This test follows a practical workflow: GNSS at the start of cruise, then no GNSS or base station; airspeed/heading/barometer aiding; wind estimation; waypoint steering on estimated position; moving PPM recording and delayed measurement use. It is not an actual-aircraft performance claim.

Reproduce in the existing orca Python environment, from the magnnav workspace:

1. `python ppm_speed_study/check_field_operation.py`
2. `python ppm_speed_study/field_operation.py run --shard 0 --shards 8` and shards 1 through 7.
3. `python ppm_speed_study/field_convergence.py`
4. `python ppm_speed_study/analyze_field_operation.py`
5. `python ppm_speed_study/verify_field_operation.py`
6. `python ppm_speed_study/field_animation.py`
7. `python ppm_speed_study/build_field_report.py` in the ReportLab/pypdf environment.
8. `python ppm_speed_study/package_field_operation.py`

The existing Python is `/Users/mehulbandhu/Projects/orca-magnav-drive/.venv/bin/python`. Set OPENBLAS_NUM_THREADS=1 and OMP_NUM_THREADS=1 per worker. Report creation uses the bundled ReportLab/pypdf Python. FFmpeg creates the movie. The native survey, prepared map and original fl modules/calibrations are needed for recomputation; they are not needed to view the outputs. Large map caches are omitted from the ZIP.

The same mission IDs 1000-1099 cover all instruments, speeds and profiles. Benchmark IDs 0-5 and numerical-check IDs 2000-2003 are separate. The movie uses the first fixed evaluation ID and finishes with an ensemble results card. No successful run is selected for display. `before_bandlimit_fix/` is excluded development output, not part of the reported statistics.

Definitions:
- Typical flight error: median across 100 missions of each mission's median position-estimation error, sampled every 0.1 s.
- Destination miss: true aircraft distance from the goal when onboard navigation declares arrival.
- Home miss: true distance from the actual starting location when return arrival is declared; it includes uncertainty in the original GNSS fix.
- Both-goals success: destination and home both within the stated tolerance, counting nonarrival as failure.
- P95 goal miss includes every mission; a nonarrival has no finite arrival-error bound. A good median does not remove failure tails.
- Coverage is evaluated on common 1 Hz filter epochs; model probabilities are not automatically calibrated operational integrity bounds.

The actual airframe, IMU, mount, Pico firmware/receiver and field environment are not calibrated here. Platform magnetic interference remains excluded. Terrain following, full 6-DOF flight and target-processor feasibility are unvalidated. The 10 deg/h gyro profile is a reference scenario; the 100 deg/h profile also includes field mismatch and dropouts, not an empirical probability model.
