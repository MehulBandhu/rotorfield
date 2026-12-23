Flights 43 and 41, 1 December 2026. The original ZIPs are unchanged. The input/ folder holds snapshots of the CSVs, logs and metadata. We kept the revised Flight 38 calibration fixed. The pilot confirmed that the hardware was unchanged and identified the landings in Flight 41.

Reproduce using /Users/mehulbandhu/Projects/orca-magnav-drive/.venv/bin/python with MPLCONFIGDIR=/private/tmp/magnav_mpl and OPENBLAS_NUM_THREADS=1:
  analyze.py 43
  analyze.py 41
  publish.py

Flight42 was inventoried only. No additional magnetic filtering, refit, current subtraction or altitude-to-Z subtraction. Quiet thresholds all unchanged: zero windows pass. Highest-window results are not quiet-hover claims. Source hashes and limitations are in report.html. Review ZIP excludes raw input snapshots and per-sample range CSVs; these remain in the workspace.
