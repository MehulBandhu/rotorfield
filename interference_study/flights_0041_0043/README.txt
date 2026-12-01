Flights43 then41, 1 Dec2026. Original ZIPs in Downloads unchanged; CSV/log/metadata snapshots in input/. Calibration remains the fixed revised Flight38 model. User confirmed unchanged hardware and Flight41 landings.

Reproduce using /Users/mehulbandhu/Projects/orca-magnav-drive/.venv/bin/python with MPLCONFIGDIR=/private/tmp/magnav_mpl and OPENBLAS_NUM_THREADS=1:
  analyze.py 43
  analyze.py 41
  publish.py

Flight42 was inventoried only. No additional magnetic filtering, refit, current subtraction or altitude-to-Z subtraction. Quiet thresholds all unchanged: zero windows pass. Highest-window results are not quiet-hover claims. Source hashes and limitations are in report.html. Review ZIP excludes raw input snapshots and per-sample range CSVs; these remain in the workspace.
