# Reproduce the paired simulations

Run from the project root on the study Mac. The original source survey stays in Downloads. Run a fresh study in a separate checkout to keep the current results and frozen manifest intact.

## Inputs

- GSI Block-8 files in ~/Downloads/MAGNETIC, under GRIDS/GEOTIFF/TAIL_TMI_GE.tiff and DATABASE/XYZ/mag.XYZ. The grid SHA-256 for this study is 36dfbe0fcd599a43e5354268005a1fa2409db0ce622c01ad77072171dcad7017.
- Local F450 fit in survey_reference/explorer/demo/f450_return_study/input_profile.json.
- Local files in studies/ppm_speed_study including results/prepared.npz for the three locations to exclude, ppm_waveform.py and realistic_navigation/results/waveform_calibration.csv for synthetic signal fits.
- Apple silicon, Clang, Eigen 3 under /opt/homebrew/include/eigen3, Python 3.12 with NumPy, SciPy, pandas, rasterio, pyproj and Pillow with WebP support. The video uses FFmpeg with libx264. Plot rendering uses the Arial fonts supplied on this Mac.

## Run

```sh
set -e
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1
P="$HOME/projects/orca-magnav-drive/.venv/bin/python"
cd studies/paired_ppm
mkdir -p results
"$P" prepare.py
"$P" linecheck.py
"$P" wave.py
clang++ -std=c++17 -O3 -fPIC -shared -DNDEBUG -I/opt/homebrew/include/eigen3 fusion.cpp -o results/fusion.dylib
"$P" run.py dev
"$P" run.py test
"$P" analyse.py
"$P" figure.py
"$P" coast_plot.py
"$P" animate.py render
"$P" preview.py
```

The Mac build is part of the freeze. For an exact local rerun with the saved binary and prepared inputs, start at run.py dev. Use fresh output storage for a recompile. No data download is performed. Raw inputs and large outputs stay local.

## Read the outputs

The main table in results/test.csv has 51,500 scenario records. Each combination of speed, case, method and sensor has 500 rows. These rows reuse the same 100 routes and five draws per route. Join by route, draw and speed. Do not count variants as independent flights. The separate development set has 20 routes. Case base is the reference, outage removes flow for 30 s, burst adds a 90 nT step for 30 s, quiet and strong scale the simulated aircraft disturbance. Method Plan gets only an initial fix and planned displacement, INS is the short-coast model, VIO is the feature-flow proxy. Sensor none disables magnetic updates.

In the main table, end, t60 and enroute are metres. outside95 and end_over200 are flags at the endpoint. time_outside95 is the fraction of time outside the nominal 95% ellipse. outage_end refers to the same point in time even for cases with no outage. The paired table reports positive differences for less error after adding the second sensor. The bootstrap resamples geographic blocks.

The animation replays the route and draw saved in results/example.npz. The labels on both lower plots aggregate all 500 runs. The camera and PPM assumptions are simulations. The full inertial extrapolation does not validate a 10 km dead-reckoning capability.

[Study design](METHOD.md) · [Interpretation and selected tables](../../docs/paired-simulations.md)
