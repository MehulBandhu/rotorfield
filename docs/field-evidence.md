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

We used the native static-corrected vector magnitude from the three terrace trials, with no fitted TL stage. We kept armed, in-flight samples with valid lidar and at least 12 A discharge current. Within each integer second with at least 25 samples we took the median clearance and sample standard deviation of the field. The graph plots the median of each of those quantities in each height band. Each second has equal weight. A dash means no qualifying seconds.

| Lidar clearance | Run 1, flight 41 | Run 2, flight 42 | Run 3, flight 43 |
| --- | ---: | ---: | ---: |
| 0.5–1.5 m | 146.3 nT (35 s) | 92.5 nT (24 s) | 49.6 nT (61 s) |
| 1.5–2.5 m | 24.7 nT (49 s) | 33.6 nT (20 s) | 25.4 nT (30 s) |
| 2.5–3.5 m | 25.6 nT (115 s) | 26.3 nT (81 s) | 27.1 nT (11 s) |
| 3.5–4.5 m | — | 24.1 nT (9 s) | 24.0 nT (17 s) |
| 4.5–6.5 m | — | — | 23.6 nT (32 s) |

The one-second [data table](evidence/terrace-height.csv) includes all retained seconds. Bands exclude the lower edge and include the upper edge. The aircraft moved between samples. Lateral position, orientation, electrical load and height varied together. The data support an association with quieter readings and cannot identify the source of the variation.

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
