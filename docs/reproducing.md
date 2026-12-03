# Reproducing the work

The selected maps, figures, animation, summary tables, and calibration parameters can be inspected from this checkout. Re-running the full research pipeline still needs the original flight recordings, survey data, external project modules, and scientific Python environments. The repository is not yet a self-contained reproduction package.

## Read the selected evidence

`docs/evidence/provenance.json` records each selected file's source path relative to the workspace and its SHA-256 hash. The CSVs and parameter JSONs retain the original names and precision. The [figure guide](figures/README.md), [calibration record](calibration.md), and [animation notes](media/README.md) explain the selected evidence.

With Python 3, inspect the manifest without installing packages:

```sh
python3 -m json.tool docs/evidence/provenance.json
```

The manifest identifies the selected copies. It does not independently validate the measurements, fits, or claims.

## Rebuild the site map and altitude comparisons

These two figures use the published [site summaries](evidence/flight44-47-sites.csv) and [selected native samples](evidence/flight44-47-high-altitude-samples.csv). With NumPy, pandas, SciPy, Matplotlib, and pyproj available, run from the repository root:

```sh
python studies/investor_visuals/build_gps_maps.py
```

This rebuilds the 2 km site overview and the four raw/calibrated comparisons. Recomputing the window selection and calibration still needs the excluded original inputs. The [method record](evidence/flight44-47-gps-method.json) preserves the screen limits, source hashes, and Flight 46's moving-interval exception.

## Study inputs and environments

| Study | Additional inputs needed |
| --- | --- |
| Checkerboard and map-gap studies | Original GSI survey grids, external map/model modules, scientific Python, and PyTorch for neural training |
| PPM studies | Survey snapshots, earlier spectral/noise calibration, external project modules, and study-specific environments |
| Short-flight study | Survey and flight-derived noise inputs plus the modules used by `prepare.py` |
| Flight calibration and TL | Original Flight 37–43 snapshots, revised Flight 38 calibration outputs, and saved intermediate tables |

The study instructions record the environments used on the original machine. Several scripts still refer to absolute paths outside this checkout. Those paths are historical dependencies, not installation instructions for a new machine. A single verified dependency file and portable input configuration still need to be extracted from the working environments.

## Existing local TL checks

With the original workspace inputs and scientific Python environment available, the existing verification scripts are:

```sh
python studies/interference_study/airborne_tl_study/verify.py
python studies/interference_study/airborne_tl_study/verify_quiet_comparison.py
```

These reconstruct saved coefficients or predictions and check bookkeeping against retained source files. They require excluded local outputs and archives. They do not establish absolute field accuracy or validate in-flight navigation.

Publishing scripts regenerate reports and export bundles. Some analyses also write results when loaded. Use a separate working copy for a new run and preserve the frozen inputs, protocols, and saved results used by the existing studies.

## Before a standalone reproduction release

Replace machine-specific input paths with explicit configuration, verify the dependencies in a clean environment, and choose a small releasable dataset with documented permissions. Re-run one named experiment from that dataset before describing it as reproducible from a fresh clone.

## Source cleanup

The studies now live under `studies/`. Local ignored aliases preserve paths stored in the original frozen records. Python comments were removed without changing the scientific calculations. The before/after source hashes are in [the cleanup record](evidence/source-cleanup.json); frozen-source checks recognize only those exact recorded versions. Historical plans and raw data retain their original bytes.
