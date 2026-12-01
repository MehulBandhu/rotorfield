CURRENT STUDY: OPERATIONAL SPARSE-MAP NAVIGATION
Date: 30 November 2026

Open report.html or output/pdf/OPERATIONAL_GAP_REPORT.pdf after completion.
Workspace-wide entry point: ../INDEX.html

QUESTION
Does a sparse survey filled using a neural network, Gaussian covariance
interpolator or linear interpolation improve position tracking relative to
leaving the gap empty? Each comparison uses the same physical route and
actual finer-field readings. The filled reference is never used as truth.

FILES
DESIGN.json: source data hashes, point sampling, reserved geographic windows.
VALIDATION_PLAN.json: decision rules recorded before development outcomes.
NAV_PLAN.json: final particle counts, statistical plan, source/model hashes.
radius_calibration.json: development-only empirical radius inflation.
calibration.json: field error scales and correlation parameters.
training.jsonl, training_done.json, models/neural_best.pt: training evidence.
PROTOCOL_REVISION.json: corrected empty-map boundary support and rerun record.
external_code.zip, ENVIRONMENT.json: exact external module source and versions.
data/: exact training mask and geographic arrays used in this study.
maps/: current sparse observations, independent truth targets and predictions.
inputs/: one actual flight reading/motion stream per route, shared by all maps.
results/, audit/: per-route main and fourfold-particle records.
traces/: position error, raw particle radius, posterior concentration and masks.
tables/: consolidated main/audit and paired comparative results.
validation/: invariant checks, regression fixtures and numerical audit.
CLEANUP_MANIFEST.json: reviewed deletions of older obsolete material.
reproduction_dependencies.zip: unique source/calibration files extracted
from deleted duplicate export bundles, deduplicated by content hash.

REPRODUCTION
The source checkout used by settings.py is named in DESIGN.json. The current
local scientific interpreter is:
/Users/mehulbandhu/Projects/orca-magnav-drive/.venv/bin/python
The neural interpreter with Apple MPS is:
/Users/mehulbandhu/Projects/orca-magnav-drive_removed_20261129/visual/.venv/bin/python
MPS requires host access; CPU study analysis is ordinary sandboxed work.
Use OPENBLAS_NUM_THREADS=1 and OMP_NUM_THREADS=1.

Stages in order: setup.py, train.py, prepare.py spectrum/base/neural,
calibrate.py, checks.py, regression.py, development run.py --validation,
development fourfold repeats (--validation --audit), freeze_plan.py,
run.py main, run.py --audit, analyze.py, report.py.
Sharding uses --shard i --shards n. Completed route CSVs are skipped.
Do not change sources after NAV_PLAN.json is frozen. Final verification
asserts SHA-256 equality. Do not refit on final test residuals.

WARNING ON RERUNS
Training intentionally requires a fresh training.jsonl. Freeze-plan creation
requires no final main outcome files. setup.py uses the retained previous
wide-training region mask to preserve the same geographical exclusion;
the exact sampled region and windows are independently retained in data/.
preserve_regressions.py is a one-time historical converter: its old bulk
inputs were deliberately deleted after fixtures were saved. Use the saved
validation/regression_inputs/ fixtures, not that converter, for checks.
cleanup.py and final_cleanup.py are idempotent on already-deleted paths.

INTERPRETATION
This is an ideal 1 Hz instrument test at one nominal survey altitude with a
known start and specified ground-speed-aided motion model. Four geographic
patches do not provide 100 independent geological tests. Posterior mass near
the estimate is concentration, not a global correct-match probability.
Endpoint position-estimate error is not closed-loop physical arrival miss.
Interior-gap performance does not validate beyond-survey extrapolation.
