# Fixed-wing survey replay over the GSI anomaly

Across 800 held-out passes at 120 m, compensation reduced the median per-pass RMS error against the simulated field at the boom from 3.18 to 0.55 nT. Against the map along the flight plan, the change was 15.90 to 15.51 nT. At 52 s in the example, the compensated reading was 0.13 nT above the local simulated field and 28.7 nT below the planned map reading. This pass contained only geology and the survey aircraft's own interference.

[Compare raw and compensated readings at all three heights](../../docs/evidence/fixed-wing-survey.csv).

| Height AGL | Median mapped peak-to-peak along plan | RMS effect of path deviation on the map | Compensated reading vs planned map, RMS |
|---:|---:|---:|---:|
| 80 m | 611 nT | 10.8 nT | 22.9 nT |
| 120 m | 453 nT | 7.1 nT | 15.5 nT |
| 160 m | 355 nT | 5.0 nT | 11.3 nT |

Each entry is a median of flight-level statistics. The same 800 path and noise draws are reused at every height.

## Power of a scheduled instrument check

One known positive field step lasts one second. Its time is set in advance for each pass. The score is the average reading-minus-plan during that second minus the mean of the immediately adjacent one-second windows. The one-sided cutoff is learned on 800 independent check-off passes for each condition. Counts below use 800 fresh passes at 120 m. A 0 nT step measures the false-positive rate per scheduled check.

| Step | Nominal installation | Extra correlated noise of 3 nT RMS |
|---:|---:|---:|
| 0 nT | 33/800 | 38/800 |
| 1 nT | 303/800 | 91/800 |
| 2 nT | 739/800 | 189/800 |
| 5 nT | 796/800 | 579/800 |

For a 2 nT step, nominal recovery was 92.4% (95% Wilson interval 90.3–94.0%). Recovery with additional noise was 23.6% (20.8–26.7%). The raw nominal stream also recovered 735/800 because the flanking windows already cancel much of the slow heading bias. Intervals capture held-out sampling uncertainty conditional on the fitted threshold. The signal is injected digitally into an ideal linear scalar channel. Unknown event times, source identity, and airborne object range are outside these measurements.

## What was measured and what was assumed

- Field and path. The same GSI Block 8 gradient-enhanced grid and site as the prior plan-matching replay supply the geology. The original survey used nominal 80 m AGL, 300 m flight-line spacing and 37.5 m grid cells. A local flat-plane approximation and mirror-padded Fourier upward continuation give the higher planes. An independent spatial error field has 20 nT ensemble RMS and 127 m correlation length at 80 m, and attenuates with height. Switching from reflection to edge padding changed the central 3 km square by 1.16 nT RMS at 120 m and 2.32 nT at 160 m. Both the truth generator and planned trace use the same base grid. Higher-altitude fields are modeled. The [continuation method](https://www.fatiando.org/harmonica/latest/api/generated/harmonica.upward_continuation.html) describes the height adjustment. The local data record is `exports/GSI_Matching_Demo_2026-12-04/provenance/DATA_SOURCES.txt`.
- Aircraft. A 100 s survey pass at 22–25 m/s follows a prescribed meandering line with randomized heading, centre, timing and sideways deviations. The model samples a 1.5 m nose boom at 10 Hz. The attitude and load response, installation coefficients, between-flight changes and noise are synthetic. Attitude telemetry includes biases and correlated errors. Twelve separate uniform-field calibration sorties fit the correction, which is then frozen. Slow offset drift, correlated installation noise and white reading noise are included. Optical dead-zone dropouts, propulsion harmonics, terrain clearance changes and closed-loop steering are outside the model. The observed reference installation used a CW30, Scintrex CS-VL and fluxgate. Its operators applied ±3 nT heading corrections. [Lu et al., 2023](https://doi.org/10.3390/min13081094)
- Local flight evidence. After the fixed ellipsoid calibration, the Flight 47 correction reduced the measured above-10 m standard deviation on F450 Flight 44 from 52.8 to 16.2 nT and on Flight 45 from 14.5 to 13.0 nT. Those measurements describe scatter over 19.65 and 55.05 s. Absolute error at the boom is known only in the simulation. [Held-out flight measurements](../../docs/evidence/flight47-heldout-metrics.csv)

## Reproduce

Run `python studies/fixed_wing_survey/simulate.py` from the repository root. The script accepts `--grid PATH` for the original GSI TIFF and `--out DIR` for the results. The run used Python 3.12, NumPy 2.5.5, SciPy 1.18.1, Rasterio 1.5.2, pyproj 3.8.0 and Matplotlib 3.11.2.

[simulate.py](simulate.py) writes the following files in the selected output directory.

- Example pass and instrument check (`survey_trace.png` and `example_trace.csv`)
- Paired RMS errors and individual passes (`summary.csv` and `pass_metrics.csv`)
- Scheduled checks and noise sensitivity (`scheduled_checks.csv` and `noise_stress.csv`)
