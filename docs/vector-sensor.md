# The MMC5983MA on our F450

[Back to the flight test](../README.md#5-flying-with-a-vector-magnetometer) · [Three-axis readings](evidence/rf-readings.csv) · [Sensor counts](evidence/mmc5983ma-counts.csv)

## Sensor noise

We used the 100 Hz bandwidth setting for both flights. Bandwidth controls the time the chip spends on a measurement. We alternated two measurements to get one vector, giving us about 42 vectors per second in these two intervals.

| Bandwidth | Nominal measurement time | Typical total RMS noise |
| ---: | ---: | ---: |
| 100 Hz | 8 ms | 40 nT |
| 200 Hz | 4 ms | 60 nT |
| 400 Hz | 2 ms | 80 nT |
| 800 Hz | 0.5 ms | 120 nT |

These are MEMSIC’s specifications for the chip. The manufacturer also lists a typical axis alignment error of ±1° and transverse sensitivity of ±0.8%. The 18-bit output changes in steps of about 6.10 nT per count. A small step size alone tells us little about how closely two readings will agree.

The [MEMSIC datasheet](https://cdn.sparkfun.com/assets/a/b/7/7/2/19921-09102019_MMC5983MA_Datasheet_Rev_A-1635338.pdf) gives the specifications on page 2 and the bandwidth settings under Internal Control 1. We converted milligauss to nanotesla using 1 mG = 100 nT.

The [photograph of our F450](assets/f450-boom.jpg) shows how we mounted the sensor. We haven’t tied the photograph to an individual flight.

## What changes in flight

Each axis responds to a different component of the field. The length of that three-dimensional vector gives the total field strength. Turning the sensor in a uniform field should leave that length unchanged. An offset on one axis, unequal sensitivity across axes or a field from the aircraft can all change the measured length as the aircraft rotates.

We made two corrections and kept them fixed during the tests.

1. On the ground we rotated the aircraft with the propellers off. We fitted an ellipsoid to the three-axis readings to estimate the offset, relative gains and coupling between axes. This leaves the overall scale unverified.
2. In the air we fitted a reduced Tolles–Lawson model to 73.4 seconds of manoeuvres at the quiet site. Three linear and five quadratic terms describe how the remaining interference changes with the field direction in the sensor frame. We fitted no eddy-current terms. No training window passed our original 0.6 m height stability limit. We used the exploratory 1.0 m limit described in the [test protocol](evidence/flight47-calibration-protocol.json).

The ground recording was 38 and the training flight was 47. We tested the fixed model on earlier flights 44 and 45. We took the intervals where the aircraft was flying, the motors were armed, current exceeded 12 A and projected height was at least 10 m on the 20 Hz evaluation grid. We then returned to the original sensor readings within those time windows.

## Reading the plots

![Raw and corrected changes in total field against elapsed time for each pass](assets/vector-flight.png)

Red shows the deviation from the raw mean. Blue shows the deviation from the corrected mean. The upper plots overlay both traces on a ±3,000 nT scale. The lower plots show just the calibrated trace over ±120 nT. Only the plotted traces have their own means removed. The CSV retains the fields in full.

| Interval | Vector pairs | Raw mean | Ground correction only | Both corrections |
| --- | ---: | ---: | ---: | ---: |
| 19.65 s | 828 | 55,965.1 nT | 42,089.2 nT | 42,067.1 nT |
| 55.05 s | 2,329 | 47,999.7 nT | 42,080.1 nT | 41,996.0 nT |

Spread is the sample standard deviation of each column of field strengths within a pass, using a divisor of *n* − 1. We calculated total reduction as 100 × (1 − final spread / raw spread). For the contribution from TL alone we used the spread after ground calibration as the starting point. TL reduced that remaining spread by 54.7% and 3.9%, respectively. Motion, local field changes, electronics and residual interference can all contribute. We had no simultaneous independent reference for absolute error.

The [earlier flight analysis](clean-site.md) used a low-pass filter at 8 Hz and resampled the vectors to 20 Hz. Here we show each native pair with no additional smoothing. This explains the different spreads in the two analyses. The chip’s single-measurement noise specification and the spread of a calibrated magnitude made from paired readings describe different quantities.

## Comparing with the land survey

We used the highest two-second interval at each site that met our [motion and height criteria](evidence/flight44-47-gps-method.json). Three flights passed the relaxed screen. We left D out of the land comparison because the aircraft was moving too quickly. The [four-site table](field-evidence.md#four-flight-sites) includes that interval. We picked the intervals using telemetry before comparing magnetic values.

| Site | Recording | Height | Total field | Drone anomaly | Land anomaly | Separation |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| A | 44 | 12.9 m | 42,061.8 nT | +222.1 nT | +254.2 nT | 407 m |
| B | 45 | 16.2 m | 41,994.4 nT | +154.4 nT | +254.2 nT | 342 m |
| C | 47 | 11.1 m | 41,859.1 nT | +20.9 nT | +25.1 nT | 248 m |

Each drone mean includes 81 paired readings. A and B are about 100 m apart and share the nearest ground station. C is roughly 1.3 km south-east of A. We fitted the TL model on the flight at C, so only A and B are independent of that fit.

![Local positions and anomalies at three flight sites and two ground stations](assets/vector-sites.png)

On the left, the axes measure metres east and north from A. The dashed lines connect each drone position to its nearest ground station. The right panel plots the anomaly in nT. Blue circles show the drone readings and red diamonds show the land survey.

We searched 1,219 stations in the Bangalore and Bengaluru Rural district layers from the [National Geoscience Data Repository](https://geodataindia.gov.in/about_us). We used the nearest station by horizontal distance on the WGS84 ellipsoid. Both matches come from the Bangalore layer on sheet 57G/08. Station 321793 is nearest to A and B. Station 321708 is nearest to C.

The two surveys use different background fields. We subtracted the International Geomagnetic Reference Field (IGRF-14) at the drone’s position, GPS ellipsoid height and flight-controller time from the calibrated drone mean. For the land survey, we subtracted the reference field supplied with each station from its measured total. We made no adjustment to force the two surveys to agree.

The drone measured a smaller anomaly than the land survey at all three sites. The differences were 32.1, 99.8 and 4.2 nT. The two datasets agree on the broad north–south change. The separation between stations, different measurement heights and missing land survey dates limit what we can infer about absolute accuracy. The district layers do not specify the exact IGRF version or base-station corrections.

### Comparing with PPM-Lite

We compared total field strengths here. The mean of the [50 station values](evidence/ppm-ground-grid.csv) was 41,899.5 nT. Of the 51 readings that went into the grid, 16 had a GPS fix. We used their median latitude and longitude to locate the plot approximately. Site B was closest, about 22 m from that position horizontally. Its mean was 94.9 nT higher. The instruments sampled different positions, heights and times, so the difference includes more than sensor error.

[Site data with relative coordinates](evidence/vector-sites.csv) · [All four screening results](evidence/flight44-47-sites.csv) · [Rebuild the comparison](../studies/investor_visuals/vector_sites.py)

## Navigation simulation

We ran the same 100 prescribed routes over the GSI Block-8 airborne survey for each case. The land stations above were used only for the field comparison. Each simulated aircraft had the same initial estimate, wind, heading and ground velocity measurements in every case. We scored horizontal position error at 10 km.

| Inputs | Median error | Better than motion alone |
| --- | ---: | ---: |
| Motion alone | 327 m | — |
| Motion and reference magnetic model | 21 m | 100 of 100 |
| Same model with short-pass fluctuations | 49 m | 93 of 100 |
| Same model with moving-survey fluctuations | 675 m | 23 of 100 |

We added fluctuations from the flights to simulated magnetic readings in eight-second blocks. For the short passes, we averaged the [filtered recordings](evidence/flight-tl-traces.csv) over each complete second and removed each pass mean. For the stress test, we did the same with a [separate moving survey](evidence/rf-transect.csv). That survey includes genuine changes in position and height. Treating all those changes as interference exaggerates the disturbance a sensor alone would introduce.

The simulated readings and the position estimator shared the same underlying map. These results show sensitivity to the assumed disturbances. We have yet to demonstrate this navigation performance on the aircraft.

[All 100 paired routes (CSV)](evidence/rf-drift-trials.csv) · [Simulation driver](../studies/investor_visuals/review/trials.py)

## Working with the data

- [Sensor counts](evidence/mmc5983ma-counts.csv) contains 6,314 conversions. Within each pass, consecutive rows form non-overlapping pairs. The polarity column `pol` identifies SET (+1) and RESET (−1). For each axis, subtract the RESET count from the SET count and multiply by 6.103515625 / 2 to get nT.
- [Three-axis readings](evidence/rf-readings.csv) contains 3,157 pairs. The `bx_ut`, `by_ut` and `bz_ut` columns give the original paired vector in µT. The `raw_total_nt`, `static_nt` and `final_nt` columns give the magnitude before correction, after ground calibration and after both corrections in nT.
- In both files, `pass_s` is the duration of the selected interval and `elapsed_s` is time in seconds from its start. The pair time is the midpoint of the two conversions. The first conversion can fall just before zero when the midpoint lies inside the interval. Both files omit GPS coordinates and absolute timestamps.

[Calibration coefficients](evidence/flight47-calibration-package.json) · [Verify the counts and regenerate the graph](../studies/investor_visuals/vector_flight.py)
