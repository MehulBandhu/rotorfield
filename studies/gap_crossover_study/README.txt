MAGNETIC MAP GAP STUDY — COMPLETED 30 NOVEMBER 2026

Read output/pdf/GAP_CROSSOVER_REPORT.pdf or report.html. Figures are in figures/.
The study concerns position tracking along identical physical trajectories,
not closed-loop aircraft arrival error at destination B.

Primary experiment
100 physical 20 km missions, each run under 17 artificial mask geometries.
Seven original methods: full map, two no-map policies, narrow-trained NN,
wide-trained NN, selective wide NN, dead reckoning. The frozen primary test
has 42 checkerboard contrasts. See NAV_PLAN.json and DESIGN.json.

Secondary extension
Gaussian-process and linear-fill navigation use all the same missions and
calibration data. This extension was recorded after field reconstruction
was measured and before primary NN navigation outcomes were inspected.
See REFERENCE_PLAN.json. It does not change the primary inference family.

Files
mission_metrics.csv: all 15,300 main/reference rows (100 x 17 x 9).
summary.csv: per-condition medians, empirical tails, coverage and recovery.
paired_contrasts.csv: frozen NN-vs-empty inference with simultaneous bounds.
inference.json: block bootstrap details and persistent-harm decisions.
audit_metrics.csv: all 1,700 audit rows (10 x 17 x 10, including overtrust).
particle_paired.csv and particle_summary.csv: numerical sensitivity.
audit_contrasts.csv: same ten missions, contrast changes at 4x particles.
full_map_comparisons.csv: descriptive paired comparisons with full maps.
leave_block_out.csv: descriptive sensitivity to each of five spatial blocks.
within_gap_progression.csv and within_gap_summary.csv: aligned 0.25 km bins.
reconstruction*.csv: hidden resolved-field errors, separate from navigation.
models/: new NN checkpoints. Earlier narrow model is preserved in the
parent checkerboard_study/models/best_711.pt.
inputs/: identical physical observations and true path per mission.
maps/: full field, masks, visible-only interpolant, GP and both NN predictions.
traces/: all main position estimates, errors, radii, support and update data;
selected audit traces (missions 0 and 50) are also saved.
validation/: algebra, geography, feature-leakage, calibration and performance
checks. NAV_PLAN.json records the original simulation source hashes.

Interpretation
Each gap RMS is computed within one physical mission and then summarized.
Primary gap scores exclude the first 2 km and require at least ten hidden
epochs; all 100 missions contribute endpoint scores. No large-error mission
is removed. The mission table preserves censored recovery counts.

Full and DR trajectories repeat across every mask; their gap-only scores
vary because each mask selects different epochs. The full-map reference
also lacks the 20 nT synthetic unresolved field.

A nominal 95% radius is a local conditional particle-filter radius, not a
probability of correctly acquiring a globally unknown location. mean_inlier
is the likelihood-mixture component probability; it is not localization
confidence. Wide-NN skill and discrepancy were calibrated on three separate
geographical patches, not on final navigation outcomes.

One survey, 32 overlapping patches and five coarse centre blocks limit
geographical inference. 100 missions are not 100 independent surveys.

Reproduction
Scientific Python used:
/Users/mehulbandhu/Projects/orca-magnav-drive/.venv/bin/python
Torch GPU training environment:
/Users/mehulbandhu/Projects/orca-magnav-drive_removed_20261129/visual/.venv/bin/python

Source map data and mp modules remain in the existing project and archive;
see data_provenance.json and design.py source() for their locations.
Saved checkpoints and maps avoid retraining nondeterminism on MPS.

run.py is the frozen reference implementation. run_fast.py uses an exact
weighted-quantile optimization with unchanged particle/weight transitions
and random streams. Full calibration flights matched bit for bit; see
validation/performance_revision.json and quantile_equivalence.json.
The eight completed reference-implementation main missions are retained;
all incomplete missions restarted identically with the optimized version.
The unused trigonometry optimization experiment was not adopted.

The broad stages are:
design.py; train.py; prepare_maps.py base; prepare_maps.py neural;
calibrate.py in shards and --combine; checks.py; freeze_plan.py;
run_fast.py in eight shards; fingerprint_inputs.py;
run_fast.py --audit in shards; run_references.py for main and audit;
analyze.py --fields; analyze.py; progression.py; secondary_checks.py;
geography.py; report.py.
finish_pipeline.py orchestrates the post-primary runs. Do not overwrite a
frozen plan, saved checkpoint or result when reproducing this experiment.

Conclusion: the apparent NN harm boundary is not a physical map-gap limit.
The oracle-mean control reproduces much of the checkerboard harm with
correct map values and the frozen NN uncertainty model. Repair and validate
the uncertainty/estimator pipeline before claiming a deployment threshold.
