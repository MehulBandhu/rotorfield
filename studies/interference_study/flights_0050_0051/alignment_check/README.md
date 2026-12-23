# Flight 50 relative alignment check

Could one constant offset explain part of the difference between Flight 50 and the two earlier climbs? We tried this after reviewing all three flights. We left the calibration and the original readings unchanged.

## Comparing the climbs

We paired one-second readings using position and height alone. Each pair had to be within 3 m horizontally by GPS and within 0.5 m in pressure altitude. We used each second once per comparison.

For each earlier flight, we took the median difference between its readings and Flight 50’s at or below 15 m. We added that offset to Flight 50 and checked the result at or above 20 m. Both cut-offs use Flight 50’s pressure altitude. We left out the intervening heights and kept the fit and check observations at least 5 s apart on each flight.

| Earlier flight | Pairs used to fit | Offset added to Flight 50 | Pairs used to check | RMS difference before | RMS difference after |
| --- | ---: | ---: | ---: | ---: | ---: |
| 48 | 12 | +127.66 nT | 1 | 161.24 nT | 33.58 nT |
| 49 | 3 | +115.30 nT | 10 | 127.65 nT | 14.01 nT |

We used the same check pairs before and after alignment. Flight 48 supplied only one check pair. The ten pairs for Flight 49 came from closely spaced seconds on one climb. The 14.01 nT figure measures relative disagreement on those pairs. An independent instrument at comparable positions and times would be needed to measure absolute accuracy.

## Two points on Flight 50

We averaged two seconds around the highest point and two seconds around the point furthest from launch. The aircraft moved about 18.7 m horizontally and 24.8 m vertically between them.

| Window | Mean field | Sample SD | Mean pitch | Mean yaw | Mean current |
| --- | ---: | ---: | ---: | ---: | ---: |
| Highest | 41,698 nT | 23 nT | 1.5° | 49.5° | 18.9 A |
| Furthest from launch | 42,159 nT | 81 nT | 13.3° | 49.1° | 22.6 A |

The two offsets would put the first mean between 41,813 and 41,826 nT and the second between 42,274 and 42,287 nT. These ranges reflect the choice of comparison flight. Either offset leaves the 461 nT difference intact.

Across the three calibrations with Tolles–Lawson compensation the difference ranged from 449 to 471 nT. All three could share errors. On the outward and return legs, no pair at least 5 s apart met both position and height limits. We couldn’t check whether the same reading recurred at the same place.

The field can change with position, time and aircraft interference. A local magnetic field can raise or lower the measured total depending on its direction. A single climb can’t tell us how the field will vary with height elsewhere or what value it will approach. We fitted no limiting value and kept the International Geomagnetic Reference Field out of the calibration.

## Reproducing the check

Follow the [flight analysis instructions](../README.txt) through `full_maps/analyze_details.py`. With those local results and the same Python environment, run this command from the repository root.

```sh
python studies/interference_study/flights_0050_0051/alignment_check/analyze.py
```

[The method record](METHOD.json) includes the input checksum and matching rules. Local outputs are `offset_check.png`, `offset_check.svg`, `offset_check.csv`, `pairs_with_alignment.csv`, `peak_diagnostics.csv` and `contrast_by_calibration.csv`.
