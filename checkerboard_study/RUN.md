# Reproduction

PLAN.json freezes the model, data hashes, masks, training seeds and schedule. METHOD.md explains the finite-bank diagnostic and its limits. All output stays in this folder.

The Torch environment moved during repository cleanup. It is used read only at:

```
/Users/mehulbandhu/Projects/orca-magnav-drive_removed_20261129/visual/.venv/bin/python
```

The survey grids and spectrum are also loaded read only from the cleanup archive when absent in the active project. No files are restored into that project. On this host the execution sandbox hides the GPU; normal MPS training used approved host execution. Logs explicitly record device=mps. The initial CPU-only probe is separate under cpu_probe/ and is not a training continuation.

Stages:

```
python experiment.py prepare
python experiment.py train --seed 711
python experiment.py train --seed 712
python experiment.py baselines
python evaluate.py
python analyze.py
python checks.py
python verify_results.py
python report.py
```

Use the archived Torch Python for prepare/train/evaluate. Scientific Python at ../Projects/orca-magnav-drive/.venv supports baselines/analyze/checks/verify. The bundled primary runtime supports report.py (ReportLab). Baselines accept --shard and --shards for independent CPU workers. The fresh training commands refuse to overwrite an existing training log. Checkpoints are selected on validation only; test scoring occurs after both runs finish. No new navigation is run.

The original held-out region has been studied previously. New networks do not train on its values, but this is not a new external survey or a prospective blind field trial. Test windows overlap. Fixed training-bank replay is intentionally optimistic; use geographic-test results for generalization.
