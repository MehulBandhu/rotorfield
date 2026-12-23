# Field measurements and reconstruction

[Back to the flight sites](../README.md#what-we-measured-at-four-flight-sites) · [Python figures](../studies/paired_ppm/lockstudy/figures.py)

## Four flight sites

The four dots correspond to GPS means in [four two-second windows](evidence/flight44-47-sites.csv). We used geodesic distance and azimuth from A on WGS84 to draw local east and north. The blue to red background is an inverse-distance-squared weighted average of the four window means at each display point. It extrapolates beyond the sites. The illustration shows neither uniform survey coverage nor a field map at a single altitude. We did not use it as a navigation map.

| Site | Flight | Height | Mean ± SD after static calibration and TL | Samples |
| --- | ---: | ---: | ---: | ---: |
| A | 44 | 12.9 m | 42,061.8 ± 23.4 nT | 81 |
| B | 45 | 16.2 m | 41,994.4 ± 18.2 nT | 81 |
| C | 47 | 11.1 m | 41,859.1 ± 20.6 nT | 81 |
| D | 46 | 5.3 m | 42,085.6 ± 26.4 nT | 91 |

C provided the calibration flight. D failed the 0.35 m/s speed criterion. Its highest candidate window remains visible as an open circle. SD describes variation within the sample and does not quantify absolute accuracy. [Individual readings](evidence/flight44-47-high-altitude-samples.csv) · [Ground comparisons](vector-sensor.md#comparing-with-the-land-survey)

## Terrace height

![Measured field by lidar clearance on two terrace flights, with one standard deviation either side of the mean.](assets/terrace-climbs.png)

We returned to the terrace for flights 48 and 49, shown as the first and second flights here. Flight 47 was the calibration flight at an open site. We applied the [same ground and in-flight corrections](calibration.md#current-candidate-flight-47) to both terrace flights. We left the offsets between flights intact.

The [258 one-second averages](evidence/terrace-climbs.csv) come from 10,942 pairs of sensor readings. We calculated field magnitude and applied the correction to every pair before averaging. Each second contains at least 25 pairs spanning at least 0.9 s with no gap of 0.1 s or longer. At least 80% of samples had a valid lidar height. We used the median vertical clearance to the surface below the aircraft to group each second, including the lower boundary of each band and excluding the upper one.

Each faint dot is a one-second mean. Each large marker is the mean of those dots for one flight and height band. The error bars extend one sample standard deviation either side of that mean. The bars on the right show the same spread in nT. The CSV column `sd_nt` measures variation *within* one second. To reproduce the graph, calculate the sample standard deviation of `mean_nt` *across* seconds.

| Lidar clearance | First flight, mean ± SD (nT) | Seconds | Second flight, mean ± SD (nT) | Seconds |
| --- | ---: | ---: | ---: | ---: |
| 0.5–3 m | 40,855.1 ± 447.7 | 22 | 40,572.5 ± 423.3 | 16 |
| 3–6 m | 40,979.0 ± 52.6 | 52 | 40,942.9 ± 73.0 | 9 |
| 6–10 m | 41,133.5 ± 61.1 | 22 | 41,108.3 ± 52.3 | 9 |
| 10–15 m | 41,346.6 ± 71.7 | 26 | 41,314.6 ± 60.6 | 10 |
| 15–20 m | 41,526.5 ± 38.7 | 22 | 41,504.9 ± 41.2 | 9 |
| 20–25 m | 41,647.7 ± 19.8 | 32 | 41,608.1 ± 25.4 | 12 |
| 25–30 m | — | — | 41,674.0 ± 15.3 | 17 |

The lowest band includes takeoff and landing. One second on each flight fell below 39,300 nT, which widened the spread considerably. Even leaving that band out, the mean field rose by 668.6 and 665.1 nT between 3–6 m and 20–25 m, the highest band both flights reached.

These are moving passes. Neither flight met the strict hover criteria. Position, attitude, height and motor current all varied. Without an independent reference at the sensor we can’t measure absolute error or separate the building’s field from the aircraft’s contribution.

[Flight protocol](../studies/interference_study/flights_0048_0049/PROTOCOL.json) · [Processing](../studies/interference_study/flights_0048_0049/analyze_frozen.py) · [Figure code](../studies/paired_ppm/lockstudy/figures.py) · [Back to the two flights](../README.md#terrace-has-its-own-interference)

### Earlier terrace flights

![Earlier flights show scatter within each second. The theoretical curves show how different spatial wavelengths attenuate with height.](assets/terrace-height.png)

We used the native static-corrected vector magnitude from the three terrace trials, with no fitted TL stage. We kept armed, in-flight samples with valid lidar and at least 12 A discharge current. Within each integer second with at least 25 samples we took the median clearance and sample standard deviation of the field. The graph plots the median of each of those quantities in each height band. Each second has equal weight. A dash means no qualifying seconds.

| Lidar clearance | Run 1, flight 41 | Run 2, flight 42 | Run 3, flight 43 |
| --- | ---: | ---: | ---: |
| 0.5–1.5 m | 146.3 nT (35 s) | 92.5 nT (24 s) | 49.6 nT (61 s) |
| 1.5–2.5 m | 24.7 nT (49 s) | 33.6 nT (20 s) | 25.4 nT (30 s) |
| 2.5–3.5 m | 25.6 nT (115 s) | 26.3 nT (81 s) | 27.1 nT (11 s) |
| 3.5–4.5 m | — | 24.1 nT (9 s) | 24.0 nT (17 s) |
| 4.5–6.5 m | — | — | 23.6 nT (32 s) |

The one-second [data table](evidence/terrace-height.csv) includes all retained seconds. Bands exclude the lower edge and include the upper edge. The aircraft moved between samples. Lateral position, orientation, electrical load and height varied together. The data support an association with quieter readings and cannot identify the source of the variation.

### Height model

A local source can push the field reading down or up. As we climb, that contribution weakens, so the total reading can rise even as interference fades. This is also why we want to navigate close to the height at which we surveyed the map.

For a magnetic potential field in a source-free layer, a spatial Fourier component of wavelength λ retains a fraction exp(−2π Δh / λ) of its amplitude at an additional height Δh. A 3 m increase leaves about 2.3% of a 5 m component and 82.8% of a 100 m component. This applies to spatial variations from sources below the aircraft. It does not describe the whole Earth field or a motor that moves with the sensor. These curves are theoretical examples. We did not fit them to the time-domain scatter. See [Blakely, Potential Theory in Gravity and Magnetic Applications, §12.1](https://www.eoas.ubc.ca/academics/courses/eosc450/ewExternalFiles/Blakely_PotentialFieldsText.pdf#page=339).

## Reconstructing missing survey data

In [the synthetic reconstruction study](https://github.com/MehulBandhu/magnetic-navigation/blob/main/docs/problem2.md#c-compare-against-the-floor) I generated Gaussian magnetic fields. At 200 m altitude with 1 nT noise, spectral exponent 3.5 and 75% of pixels hidden, the transformer reached 0.553 nT² mean squared error. The exact conditional estimate for that distribution had an error of 0.508 nT².

I also [tested a later model on the Gawler Craton survey](https://github.com/MehulBandhu/magnetic-navigation/blob/main/docs/problem2.md#g-after-submission-transfer-across-scale-on-a-survey-grid) in South Australia. Its training used synthetic data. The aircraft had flown survey lines 200 m apart. The gridded map had pixels about 45 m across, so a model could recover structure added by interpolation between the lines. For navigation we need to test against independent measurements.

A separate study at the nominal GSI Block 8 survey height of 80 m removed parts of a real map. It evaluated hidden pixels on a filtered 200 m grid in a geographically held-out region. The Gaussian estimator used a fitted spatial covariance. A U-Net was trained on the training region. A flat baseline assigned the mean of the known pixels. Results below use RMS error on hidden pixels.

| Tile size with about half the area hidden | Mean fill | Gaussian estimate | U-Net |
| --- | ---: | ---: | ---: |
| 1.6 km | 126.4 nT | 75.4 nT | 79.1 nT |
| 3.2 km | 127.7 nT | 99.4 nT | 103.6 nT |

In the border test we measured skill as one minus the ratio of squared prediction error to squared error from the mean fill. In the first kilometre the Gaussian estimator scored 0.69 and the U-Net 0.60. Skill crossed 0.5 at 0.79 km (95% interval 0.65–1.22 km) and 0.64 km (0.52–0.94 km), respectively. The intervals resample 12 groups of windows. Both predictors tapered towards the known mean between 2 and 3 km by design. Grid spacing, hole size and distance from a survey edge are different quantities.

![Known pixels, Gaussian estimate and withheld reference on one shared colour scale](assets/survey-border.png)

The example is a 10 km square cut from the saved 100 m display grid. The middle panel uses the Gaussian estimate on the hidden side, upsampled from 200 m. All three panels subtract the same known-side median and clip at ±275 nT. The dashed line follows the mask. These colours are independent of the four-site flight illustration.

An earlier navigation comparison lost track through long gaps in the baseline with no fill. That makes its estimated navigation gain unreliable. Beyond the survey edge, the filled map gave no clear benefit over continuing on the motion estimate alone. We still need to test different flight-line spacings against a baseline that can continue through gaps, with position error and false locks scored on independent tracks.

[Tile masks](evidence/reconstruction-tile_table_test.csv) · [Border errors](evidence/reconstruction-border_skill_test.csv) · [Prediction ranges](evidence/reconstruction-prediction_range.csv)

The measurements, reconstruction and navigation comparisons are separate experiments. To regenerate the survey figure locally, set `MAP_PREDICT` to the archived study containing `viz_data/n2_gauss/background.npz` and the three results tables. The other graphs can use the included summaries.
