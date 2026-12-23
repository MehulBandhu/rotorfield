# How often should the PPM take a reading?

[All studies](../README.md) · [Later paired experiments](../../docs/paired-simulations.md)

The [first comparison](REPORT.md) ran 24 flights per case. With that few repeats the 95th percentile can move a long way with one flight. The original search also knew the relative path exactly. Its shrinking search area shows how well we could place a known shape on a map.

We then ran 42,400 [stress tests and controls](stress/REPORT.md), with 100 repeats per reported case. We held motion information in common, varied rotation and missed readings, and tested acquisition with errors in the path and the starting area. Some searches failed when the true start lay outside the assumed region.

In the main comparison with stronger motion information and dropouts, the intervals for the paired sensor differences included zero. We couldn’t pick a winner from those runs. The toroid’s performance and the dropout rates were assumptions.

## Study records

| Experiment | Design | Results or instructions |
| --- | --- | --- |
| First timing comparison | [Assumptions](DECISIONS.md) · [Audit plan](AUDIT_PLAN.md) | [Report](REPORT.md) |
| Fixed sensor | [Measurement assumptions](stationary_measurement/ASSUMPTIONS.md) | [Report](stationary_measurement/REPORT.md) |
| Motion, dropouts and acquisition | [Stress cases](STRESS_DECISIONS.md) | [Report](stress/REPORT.md) |
| Continuous motion | [Method](realistic_navigation/METHOD.md) | [Run instructions](realistic_navigation/RUN.md) |
| Flight conditions | [Method](field_operation/METHOD.md) | [Run instructions](field_operation/RUN.md) |
| Ground velocity | [Method](ground_velocity_study/METHOD.md) | [Run instructions](ground_velocity_study/RUN.md) |
| Destination sensitivity | [Method](destination_sensitivity/METHOD.md) | [Run instructions](destination_sensitivity/RUN.md) |
| Project filter | [Comparison](project_filter_bridge/METHOD.md) | Requires the original filter environment |

Extra repeats vary the simulated disturbances on the existing routes. The original survey, spectral calibration, software environments and intermediate outputs remain local.
