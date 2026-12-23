# Study code

[Project](../README.md) · [Data and methods](../docs/README.md) · [Experiment history](../docs/journey.md)

To check published numbers from the saved data, run `python3 studies/check_results.py` from the repository root. The [checker](check_results.py) uses Python’s standard library.

## Flight recordings

- [Calibration and interference](interference_study/airborne_tl_study/README.txt) covers ground calibration, Tolles–Lawson fits and transfer to other flights. The [flight notes](../docs/clean-site.md) explain how the two test intervals were chosen.
- [Later terrace flights](interference_study/flights_0048_0049/README.txt) and [return passes](interference_study/flights_0050_0051/README.txt) used fixed corrections. The [alignment check](interference_study/flights_0050_0051/alignment_check/README.md) shows why matching the shape of a trace leaves the absolute offset unresolved.
- [Figure scripts](investor_visuals/review/README.md) reconstruct the calibration fit and compare simulated routes using disturbances drawn from those recordings. [GPS figures](investor_visuals/build_gps_maps.py) can be rebuilt from the included tables.

## Sensor and navigation tests

| Study | What we varied |
| --- | --- |
| [PPM timing](ppm_speed_study/DECISIONS.md) and [stress tests](ppm_speed_study/README.md) | The first 1,296 runs covered six speeds and nine sensor cases. The extension included 42,400 simulations and controls for motion, dropouts and acquisition. |
| [Short flights](short_flight_study/README.txt) | We added disturbances from the F450 logs to 180 random routes of 0.5–5 km, then ran follow-up tests. |
| [Paired sensor replays](paired_ppm/REPRODUCE.md) | We changed measurement interval and noise while keeping motion and route disturbances paired. |
| [20 km comparison](paired_ppm/REPRODUCE_LONG.md) | We scored 100 routes with five sets of disturbances each. The [method](paired_ppm/LONG_METHOD.md) describes the proposed receiver and motion model. |
| [Progress and false locks](paired_ppm/lockstudy/PROTOCOL.md) | An additional 81 routes with five repeats each tested whether earlier estimates could help track progress and how often the filter became overconfident. |
| [Fixed-wing survey](fixed_wing_survey/README.md) | How path deviations change the field at the sensor compared with the map along the plan. |
| [Closed-loop simulation](../synthetic_closed_loop/README.md) | A synthetic control experiment. See the [comparison with a planned route](../docs/magnetic_matching_methodology.md). The 20 km replays above used prescribed paths throughout. |

Run counts refer to different experiment designs. Several runs can share a path, a sensor recording or the same part of a survey.

## Missing map data

- [Checkerboard reconstruction](checkerboard_study/METHOD.md) tested whether a model trained on one part of the survey could predict another. Both network seeds showed [late overfitting](../docs/assets/checkerboard-training.png). [Run instructions](checkerboard_study/RUN.md)
- [Gap comparison](gap_crossover_study/README.txt) investigated why an earlier uncertainty comparison failed.
- [Sparse maps](operational_gap_study/README.txt) compared linear, Gaussian and neural fills with leaving gaps empty on 100 paired routes across four reserved patches. See the [map versions](../docs/assets/map-fill-comparison.png) and [limits of the comparison](../docs/field-evidence.md#reconstructing-missing-survey-data).

## Inputs

These are research scripts from several experiments. Full reruns can require local sensor logs, map grids, model checkpoints, external Python modules or a compiled solver. Some older scripts assume the original working paths. The published tables are sufficient for the checks above.

[Source integrity](source_integrity.py) checks historical code against the versions in the [cleanup record](../docs/evidence/source-cleanup.json). The original experiment plans retain their source hashes.
