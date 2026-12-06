Airborne Tolles–Lawson calibration experiments

Question: does a correction fitted on one recording improve the others?

The full Flight 37 TL model transfers poorly. A residual candidate trained on
Flights 41 and 42 gives modest scatter reductions on Flights 37 and 43.
These are exploratory comparisons, not absolute field-accuracy measurements.

Model and regularization selection use source-flight validation. The pooled
extension is retrospective: these recordings had already been explored.
No candidate coefficients have been deployed.

Local reproduction, with the original inputs and scientific environment:
  python pooled_analysis.py
  python publish.py
  python verify.py

Run from this directory. The pooled script also runs the single-flight analysis.
Inputs include the raw Flight 37 snapshot, native tables for Flights 41–43,
and the revised Flight 38 static calibration. Original logs remain unchanged.
Report generation writes local figures, summary exports, and a review archive.

For the public summary and selected tables, start with ../../../docs/journey.md.
Full reproduction requirements are in ../../../docs/README.md#reproducing-the-work.
