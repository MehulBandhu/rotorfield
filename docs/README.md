# Repository guide

Start with the [project overview](../README.md) for the animations, hardware, and flight results. The repository contains research code as well as selected results.

```text
README.md            Project overview
studies/             Python source, grouped by experiment
docs/
  README.md          This guide
  journey.md         Experiments and decisions
  hardware.md        PPM and aircraft setup
  clean-site.md      Off-terrace flight results
  calibration.md     Parameters and validation
  assets/            Photos, plots, GIF previews, and videos
  evidence/          Result tables, fitted models, and source records
```

The [study guide](../studies/README.md) lists the seven experiment folders. Their names and internal layout are retained because the scripts import one another and refer to frozen inputs.

The [visuals guide](assets/README.md) explains the plots and animations. The [evidence manifest](evidence/provenance.json) records their sources and hashes. Selected media and result tables are versioned; raw flight recordings, survey snapshots, arrays, checkpoints, bulk outputs, and exports remain local.

## Reproducing the work

The published figures and tables can be inspected from a checkout. The full research pipeline still needs excluded inputs, external project modules, and the scientific Python environments used for each study. This is not yet a standalone reproduction package.

| Study | Additional inputs |
| --- | --- |
| Checkerboard and map-gap studies | GSI grids, map/model modules, scientific Python, and PyTorch for training |
| PPM timing and speed | Survey snapshots, spectral/noise calibration, external modules, and the study environments |
| Short-flight study | Survey and flight-derived variation inputs plus the modules used by `prepare.py` |
| Flight calibration and TL | Original flight recordings, calibration outputs, and intermediate tables |

Several study scripts retain machine-specific input paths. Use a separate working copy for new analyses: some scripts write results when run or imported. Preserve frozen inputs, protocols, and saved results.

### Rebuild the selected GPS figures

With NumPy, pandas, SciPy, Matplotlib, and pyproj installed, run from the repository root:

```sh
python studies/investor_visuals/build_gps_maps.py
```

This rebuilds the 2 km site map and four raw/calibrated comparisons in `docs/assets/` using the published [site summaries](evidence/flight44-47-sites.csv) and [native samples](evidence/flight44-47-high-altitude-samples.csv). Recomputing the window selection and calibration requires the original inputs. The [method record](evidence/flight44-47-gps-method.json) includes Flight 46's moving-interval exception.

### Existing TL checks

With the original workspace inputs and dependencies available:

```sh
python studies/interference_study/airborne_tl_study/verify.py
python studies/interference_study/airborne_tl_study/verify_quiet_comparison.py
```

These check saved coefficients, predictions, and bookkeeping. They do not establish absolute field accuracy or validate navigation in flight.

Before a standalone release, replace machine-specific paths with configuration, verify dependencies in a clean environment, and reproduce one named experiment from a documented, releasable dataset.

## Updating GitHub

The GitHub repository is [MehulBandhu/rotorfield](https://github.com/MehulBandhu/rotorfield) and is public. The local working folder is named `magnav`.

Review and stage the specific files for an update:

```sh
git status --short
git add path/to/changed-file
git diff --cached --stat
git diff --cached
git commit -m "Describe the change"
git push origin main
```

Put selected images and videos in `docs/assets/`, and tables or fitted parameters in `docs/evidence/`. Add captions to the [visuals guide](assets/README.md) and source hashes to the manifest. Keep media links relative to the Markdown file; for example, the root README uses `docs/assets/`.

Record the question, setup, and outcome of new experiments in the [journey](journey.md). No redistribution license has been chosen for the project or its third-party inputs; the GSI figures do not grant rights to the underlying survey data.

## Source cleanup

All published Python files are free of comments and docstrings. Command-line help text is retained as ordinary strings. Scientific calculations are unchanged by that cleanup.

The [cleanup record](evidence/source-cleanup.json) preserves the original, intermediate, and current source hashes. `studies/source_integrity.py` accepts only those recorded versions when checking frozen source. Local ignored aliases retain the earlier study paths; historical experiment plans and measured-data files keep their original bytes.
