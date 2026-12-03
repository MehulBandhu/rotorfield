# Repository map

The repository has two main folders: `docs/` for the story and evidence, and `studies/` for the research source.

```text
rotorfield/
├── README.md                  Visual project introduction
├── docs/
│   ├── journey.md             Experiments and decisions
│   ├── clean-site.md          Latest off-terrace results and animation
│   ├── hardware.md            Aircraft and sensor setup
│   ├── calibration.md         Parameters and validation
│   ├── reproducing.md         Inputs and reproduction requirements
│   ├── github.md              Upload and update instructions
│   ├── repository.md          This map
│   ├── figures/               Selected maps and plots
│   ├── media/                 Simulation animation and video
│   └── evidence/              Tables, parameters, and source records
└── studies/
    ├── README.md              Guide to the studies
    ├── checkerboard_study/    Map reconstruction
    ├── gap_crossover_study/   Earlier uncertainty failure diagnostic
    ├── operational_gap_study/ Sparse-map tracking
    ├── ppm_speed_study/       Timing, motion, and sensor simulations
    ├── short_flight_study/    Simulations informed by flight variation
    ├── interference_study/    Physical recordings and calibration
    ├── investor_visuals/      Flight plotting scripts
    └── source_integrity.py    Frozen-source verification
```

Start with the [study guide](../studies/README.md) to choose a question. The original study names are retained inside `studies/` because the studies share inputs and modules.

## What is versioned

Source code, method notes, experiment plans, and the selected figures, animations, parameter files, and summary tables belong in Git. A new experiment should include a short journey entry, its setup version, and the evidence needed to understand the result.

Generated status files and machine run notes remain local, along with raw recordings, survey snapshots, arrays, checkpoints, rendered reports, and bulk exports. Removing them from the Git selection does not delete them from the working copy.

The [source cleanup record](evidence/source-cleanup.json) records the original source hashes and the cleaned versions. The source calculations are preserved; source-hash comparisons account for that recorded cleanup. Historical plans and measured-data files are not rewritten.

The repository remains private. No redistribution license has been chosen for the project or its third-party inputs.
