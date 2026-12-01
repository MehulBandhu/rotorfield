# PPM speed study

The original reports are an exploratory 24-flight-per-case comparison. Their endpoint p95 values are not validated tail-performance bounds. The original shrinking-area plots show local translation alignment with exact relative motion; they must not be presented as global lost-drone recovery.

The expanded study is under `stress/`, with predeclared assumptions in `STRESS_DECISIONS.md`. It uses 100 stochastic trials per reported case, shared continuous-time aiding, dropout and rotation stresses, magnetic model mismatch, the original sensor-set-2 aiding parameters, regional acquisition with an imperfect relative path and outside-prior controls, and stop-and-go missions compared at equal time.

Source routes, spectral calibration and hardware assumptions remain conditional. Extra realizations do not create extra route shapes, and simulated dropout probabilities are not measured instrument failure probabilities. The planned toroid remains unbuilt.

Run scripts and complete metadata are retained alongside their outputs. The completed addendum is `stress/PPM_STRESS_ADDENDUM.pdf`; the browser-readable version is `stress/REPORT.html`. All 42,400 simulations and controls are complete. The paired sensor-comparison intervals overlap zero in the principal stronger-aiding/dropout case; the point estimates do not establish a device winner. Regional acquisition fails some outside-prior controls.
