# Studies

The research source is grouped here. Start with the root [project overview](../README.md) for the maps, animation, calibration, and flight results, or the [experiment journey](../docs/journey.md) for the decisions.

| Folder | Question |
| --- | --- |
| [checkerboard_study](checkerboard_study/METHOD.md) | Does magnetic map reconstruction generalize? |
| [gap_crossover_study](gap_crossover_study/README.txt) | Why did the earlier map-uncertainty comparison fail? |
| [operational_gap_study](operational_gap_study/README.txt) | Do sparse-map fills improve tracking? |
| [ppm_speed_study](ppm_speed_study/README.md) | How do sensor timing, noise, and motion interact? |
| [short_flight_study](short_flight_study/README.txt) | What changes when flight variation enters the simulation? |
| [interference_study](interference_study/airborne_tl_study/README.txt) | What do the real recordings and calibration transfers show? |
| investor_visuals | Existing scripts for the selected flight plots |

Generated status files, machine run notes, bulk outputs, and raw inputs are kept locally. Source, methods, frozen experiment plans, and the selected evidence remain versioned.

`source_integrity.py` checks frozen hashes against the exact source bytes recorded before and after the comment and docstring cleanup. The [cleanup record](../docs/evidence/source-cleanup.json) preserves the original commit and hashes; it does not rewrite historical experiment plans.
