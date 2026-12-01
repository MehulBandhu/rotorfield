# Repository map

The root README is the visual introduction, from GSI survey maps through simulations, calibration, and flight recordings. `docs/` holds the experiment story and selected evidence. The original study directories hold the research source and local working records; their names are preserved because scripts refer to them.

```text
magnav/
├── README.md                       Maps, animation, runs, calibration, and flights
├── .gitignore                      Raw inputs and generated output exclusions
├── docs/
│   ├── journey.md                  Questions, experiments, and decisions
│   ├── hardware.md                 Recorded setup and photographs still to add
│   ├── calibration.md              Fitted parameters, validation, and assumptions
│   ├── github.md                   Private first upload and later updates
│   ├── repository.md               This map
│   ├── reproducing.md              Inputs, dependencies, and reproduction limits
│   ├── figures/                    Selected survey, simulation, and flight plots
│   ├── media/                      GIF preview, full video, and run notes
│   └── evidence/                   Summary tables, saved parameters, source hashes
├── checkerboard_study/             Field reconstruction and generalization
├── gap_crossover_study/            Earlier uncertainty failure diagnostic
├── operational_gap_study/          Sparse-map tracking comparisons
├── ppm_speed_study/                Timing, speed, motion, and sensor scenarios
├── short_flight_study/             Navigation simulations using flight variation
├── interference_study/             Real recordings and calibration analysis
│   ├── flight_0036/                Earlier interference analysis
│   ├── calibration_0038/           Static calibration and transfer checks
│   ├── flights_0041_0043/          Later recording comparisons
│   └── airborne_tl_study/          TL fits and cross-flight evaluation
└── investor_visuals/               Existing figure-generation scripts
```

The local workspace also contains `INDEX.html`, rendered reports, `survey_reference/`, raw snapshots, and bulk results. They remain on disk and are excluded from normal Git adds. The README uses selected copies under `docs/`, rather than linking to excluded local reports. The first GitHub upload is intended to be private; see [the setup guide](github.md).

## Read the studies by question

| Question | Start with | Type of evidence |
| --- | --- | --- |
| Can missing magnetic map values be reconstructed? | [Checkerboard method](../checkerboard_study/METHOD.md) | Held-out field reconstruction |
| Why did the earlier gap comparison become unreliable? | [Gap-crossover record](../gap_crossover_study/README.txt) | Simulation and uncertainty diagnostics |
| Do map fills help position tracking? | [Operational study](../operational_gap_study/README.txt) | Paired tracking simulations |
| What do cadence, motion, and noise change? | [PPM overview](../ppm_speed_study/README.md) | Conditional sensor and navigation simulations |
| What happened on the aircraft? | [Flight record](../interference_study/flights_0041_0043/README.txt) | Physical recordings |
| Does a calibration transfer? | [TL study](../interference_study/airborne_tl_study/README.txt) | Retrospective cross-flight analysis |
| How do recorded fluctuations affect the navigation model? | [Short-flight record](../short_flight_study/README.txt) | Simulation informed by physical recordings |

## What belongs in future updates

Commit source changes, an experiment entry, the relevant setup photograph, and a small number of figures with captions. Tie a claimed result to the source version and the inputs used. Retain failed approaches when they explain a decision.

Bulk traces, raw recordings, survey snapshots, trained weights, and export archives stay local by default. `.gitignore` is a size and publication boundary, not a substitute for checking rights, privacy, or the contents of files selected for release. No redistribution license has been chosen for the project or its third-party inputs.
