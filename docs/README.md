# Measurements and methods

[Back to RotorField](../README.md) · [Experiment history](journey.md) · [Study code](../studies/README.md) · [Films and figures](assets/README.md)

## Field measurements

| Question | Method | Measurements |
| --- | --- | --- |
| How repeatable was PPM-Lite? | [Instrument and signal](ppm-notes.md) | [Five pairs](evidence/ppm-repeats.csv) |
| Could we recognise the line we walked? | [Survey and corrections](ppm-notes.md#outdoor-survey) | [50 stations](evidence/ppm-ground-grid.csv) · [Return walk](evidence/ppm-row-walk.csv) |
| What did we put on the F450? | [Hardware](hardware.md) · [Sensor settings](vector-sensor.md) | [Three-axis counts](evidence/mmc5983ma-counts.csv) |
| Did the calibration work on other flights? | [Fit](calibration.md) · [Transfer tests](clean-site.md) | [Original pairs](evidence/rf-readings.csv) · [Filtered readings](evidence/flight-tl-traces.csv) |
| What changed with height and position? | [Terrace](field-evidence.md#terrace-height) · [Four sites](field-evidence.md#four-flight-sites) · [Land survey](vector-sensor.md#comparing-with-the-land-survey) | [Two climbs](evidence/terrace-climbs.csv) · [Earlier flights](evidence/terrace-height.csv) · [Four sites](evidence/flight44-47-sites.csv) · [Return flight](evidence/rf-transect.csv) |
| How fast did the inertial estimate drift? | [Six recorded flights](field-notes.md#what-we-know-about-drift-on-our-drone) | [Replay windows](evidence/inertial-windows.csv) |

## Simulations

| Question | Method | Results |
| --- | --- | --- |
| Can a known path identify a patch of ground? | [Bayesian search](gsi-sequence.md) | [25 updates](evidence/gsi-sequence.csv) |
| Can we find a path with noisy readings? | [Interactive PPM and GSI model](field-lab/README.md) | [9,000 trials](field-lab/README.md#how-often-did-the-right-cell-win) |
| What happens if the sensor picks up the aircraft? | [Flight-derived disturbances](field-notes.md#simulation-model) | [100 paired routes](evidence/rf-drift-trials.csv) |
| How often do we need a reading? | [Timing and noise](paired-simulations.md) | [By speed](evidence/ppm-speed.csv) · [By sensor](evidence/paired-summary.csv) |
| Does the position error keep growing? | [20 km replays](ppm-20km.md) | [500 flights](evidence/ppm-20km-flights.csv) · [By distance](evidence/ppm-20km-distance.csv) |
| How often did we trust a bad fix? | [Progress and false locks](locking.md) | [405 flights](evidence/lock-flights.csv) · [One recovery](evidence/lock-example.csv) |
| How much of a survey can we reconstruct? | [Missing tiles and survey edges](field-evidence.md#reconstructing-missing-survey-data) | [Tiles](evidence/reconstruction-tile_table_test.csv) · [Edges](evidence/reconstruction-border_skill_test.csv) |

### Earlier replays

The [flight-plan study](magnetic_matching_methodology.md) and the [synthetic return experiment](../synthetic_closed_loop/README.md) used different motion models. The earlier GSI tables cover [endpoints](evidence/gsi-endpoints.csv), [error over time](evidence/gsi-through-time.csv), [longer routes](evidence/gsi-long-routes.csv) and [return attempts](evidence/gsi-closed-loop.csv). We keep those results separate from the two 20 km studies.

## Reproducing the work

Run this from the repository root with Python 3.8 or later. It uses the standard library.

```sh
python3 studies/check_results.py
```

The [checks](../studies/check_results.py) recalculate selected statistics from the saved tables and compare reported values with the saved summaries. They don’t repeat the flights, refit the sensors or rerun the simulations.

The [study guide](../studies/README.md) lists the inputs for individual experiments. Some scripts use local paths or write to their study folder on import. To repeat a study, work in a separate copy with the original inputs. Raw telemetry, GSI grids, trained weights and most intermediate arrays stay outside the repository.

### Rebuild the selected GPS figures

Install NumPy, pandas, SciPy, Matplotlib and pyproj. From the repository root, run

```sh
python3 studies/investor_visuals/build_gps_maps.py
```

This redraws the 2 km site map and four altitude comparisons from the [site summaries](evidence/flight44-47-sites.csv) and [individual readings](evidence/flight44-47-high-altitude-samples.csv). Repeating the [interval selection](evidence/flight44-47-gps-method.json) requires the original recordings.

### Existing TL checks

With the local flight inputs and study dependencies, these scripts check saved coefficients and predictions.

```sh
python3 studies/interference_study/airborne_tl_study/verify.py
python3 studies/interference_study/airborne_tl_study/verify_quiet_comparison.py
```

## Source records

The [original evidence manifest](evidence/provenance.json) records selected file origins and hashes. The [source history](evidence/source-cleanup.json) records the earlier Python cleanup for [frozen-source checks](../studies/source_integrity.py). The project has no redistribution licence. The survey figures carry no permission to redistribute the source grid.
