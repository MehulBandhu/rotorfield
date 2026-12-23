# Matching a magnetic sequence to the GSI map

[Back to the animation](../README.md#matching-a-sequence-to-a-map) · [All 25 updates](evidence/gsi-sequence.csv) · [Final frame](assets/gsi-sequence.png) · [Source code](../studies/investor_visuals/gsi_sequence.py)

The map comes from the [Geological Survey of India’s Block 8 survey](../README.md#the-gsi-map). Both the simulated readings and the reference values come from the same map. This example isolates one question. If we know the path we took, can the changes in the magnetic field tell us where that path lies on the map?

## What the animation shows

The left panel shows magnetic anomalies on a 20 km × 20 km search area. East and north are in kilometres relative to the centre. The shading follows the magnetic field. The contour interval is 50 nanoteslas (nT), with stronger lines every 200 nT.

The upper right follows the sampling path. When a single location accounts for at least 95% of the probability, the white square outlines that patch on the left and its map appears under the path.

The lower right plots the simulated readings in turquoise. The white line shows the prediction for the best match so far, adjusted for a constant sensor offset. When another location takes the lead, the whole white line can change.

| Symbol | Meaning |
| --- | --- |
| *n* | Number of readings taken |
| *N*₉₅% | Number of gold dots. We rank locations by probability, include enough to reach 95% and keep all ties at the cutoff. |
| *p*ₘₐₓ | Probability of the leading location under the model |

## How we made the example

We chose a patch with a strong magnetic gradient, centred 0.2 km east and 3.0 km north of the search centre. The path crosses five rows of five points, reversing direction on each row. Adjacent readings are 250 m apart. We start at the southwest corner and move east.

We sampled the 100 m working grid at the nominal survey height of 80 m above ground using bilinear interpolation. We added independent Gaussian noise with a standard deviation of 21 nT to each reading. This is an illustrative noise assumption. The random seed is 20261221.

We moved the same path over 101 × 101 possible centres spaced 200 m apart. Each centre started with the same probability. The true centre is on this grid. The path’s orientation and relative positions are known exactly.

## Bayesian update

For each possible centre *c*, we subtract the map prediction at each point on the path from the simulated reading. Call these differences *rᵢ(c)*. We allow one unknown constant sensor offset for the entire path, with a flat prior. Integrating over that offset gives the following weight for each centre after *n* readings.

```text
rᵢ(c) = readingᵢ − map(c + pathᵢ)
w(c)  = exp(−Σᵢ [rᵢ(c) − mean(r(c))]² / (2σ²))
p(c)  = w(c) / Σⱼ w(j)
```

The mean and the first sum use all readings so far. The last sum runs over all candidate centres. With one reading, a constant offset can explain any difference, so all locations remain equally likely. Subsequent readings reveal the shape of the signal. The code checks the sequential updates against this expression at every step.

| Readings | Locations in the 95% set | Probability at the true centre |
| ---: | ---: | ---: |
| 1 | 10,201 | 0.0098% |
| 8 | 39 | 17.63% |
| 12 | 1 | 97.52% |
| 25 | 1 | >99.9% |

At eight readings, a different location still led. At twelve, the true centre alone accounted for 97.52% of the probability and stayed in front for the remaining thirteen readings.

These probabilities apply to this grid and these assumptions. The experiment does not estimate real flight accuracy. Uncertain motion, differences in altitude, sensor interference and errors in the map can all make a match less conclusive.

## Reproducing the figure

The [Python script](../studies/investor_visuals/gsi_sequence.py) uses NumPy, SciPy, Matplotlib and the WebP command-line encoder `img2webp`. Run it from the repository root with the local survey data directory as the argument.

```sh
python studies/investor_visuals/gsi_sequence.py /path/to/present/data
```

The script reads `truth80.npz` and `routes_random2.json`. The search centre is cell (1599, 1344) in zero-based (east, north) grid indices. The underlying survey files stay local. The [CSV](evidence/gsi-sequence.csv) contains the path, map values at the true location, noisy readings, candidate counts, posterior probabilities and leading centres for each update.
