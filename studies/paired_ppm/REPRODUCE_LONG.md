# Reproduce the 20 km replays

Start with the prepared 10 km inputs and environment in [REPRODUCE.md](REPRODUCE.md). Keep the original files in place. The additional experiment writes its own files under results/long. Use a separate checkout to retain existing results.

From studies/paired_ppm with the project interpreter in P, run the following.

```sh
set -e
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1
"$P" long_signal.py
"$P" long_setup.py
"$P" long_run.py
"$P" long_curvature.py
"$P" long_stats.py
"$P" long_plot.py
"$P" long_movie.py render
"$P" long_movie.py webp
cp results/long/relaxation.csv ../../docs/evidence/ppm-20km-signal.csv
```

The initial flat comparison lives under results/long. The published local preview and all exported tables use results/long/curvature. The second pass adds a linearised gravity curvature term because 22 minutes is a substantial part of a Schuler cycle. The two passes share the routes and synthetic recordings. The plan-based traces must be identical. Both implementations check the causal prefix and all-missing update cases on the first route. The example generator also checks that the repeated flight ends at the exact errors in the study. See [analysis notes](../../docs/ppm-20km.md).
