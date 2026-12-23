# Finding a path from magnetic readings

[Back to the experiment](../../README.md#can-we-find-the-path-we-flew) · [Download the offline demo](RotorField-Lab.zip?raw=1) · [Watch the flight](RotorField-Flight.mp4)

Unzip the download and open `RotorField-Lab.html` in a browser. Everything runs locally. In a checkout you can also open [index.html](index.html) directly.

Press Measure to start. Full screen expands the view. Use the slider at the top to replay the measurement or step through the search one reading at a time.

Edit path keeps the route so you can try a different noise level. New path draws a fresh route, starting point and errors. Reset brings back the opening example.

## The map

The map is a 20 km square from the Geological Survey of India’s Block 8 survey at a nominal height of 80 m. We used the [same area as the opening search](../gsi-sequence.md). We smoothed the 100 m working grid with a Gaussian filter of 100 m standard deviation, sampled every 200 m, subtracted the patch median and rounded to the nearest 4 nT. The faint contours are 100 nT apart. Display colours saturate at ±300 nT. The calculation uses the full range.

We generate a curved path with 20, 30 or 40 stations spaced 250 m apart. We choose a start uniformly from all grid points where the full path fits. The sample spacing is a choice for the map experiment. It says nothing about the airspeed or how often the sensor can take a reading.

## The flight

The aircraft follows the path on the map. Each white dot marks a reading. The small map below the flight stays north-up as the camera turns. The amber line shows the field on the map and the white line shows what the simulated sensor picked up. Their separation includes the offset shared by all the readings on that flight.

Dark blue marks lower field values and pale blue marks higher ones. Shading adds terrain detail. The camera and receiver use the same 200 m grid and interpolate between the same four neighbours. A 5 km strip of surrounding GSI data fills the view near the boundary. The matcher only searches inside the original square.

The ground follows NASA’s Shuttle Radar Topography Mission elevation data. Where the [satellite image](https://s2maps.eu/) covers the western part of the survey, we blend in its brightness to show roads and fields. Further east the shaded relief continues on its own. The aircraft is enlarged and the flight sped up. The spacing of the dots describes where we sample the map, not the timing of a physical flight.

Sentinel-2 cloudless by EOX IT Services GmbH (Contains modified Copernicus Sentinel data 2016). [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). We cropped, projected and recoloured the image.

## Inside one measurement

The camera pulls back to show the flight path, then moves in on the tail boom after the last reading. We ray-traced the aircraft and the toroidal coil former from the CAD models. The [blueprint](aircraft.svg) shows where the sensor could sit behind the tail. The propellers, boom, [copper winding](toroid.svg) and finishes illustrate the proposed assembly.

The white arrows show 49 groups of proton spins. We exaggerate the small polarised component so you can see it build up while current runs through the coil. Most individual spins remain disordered.

When the current stops, the groups precess at slightly different frequencies. The white dots show how their phases spread out. The gold arrow represents net transverse magnetisation. Its tip spirals inwards as the signal fades.

The animation samples a Lorentzian distribution of frequency offsets. The gold arrow follows the continuous distribution’s exponential decay. The display slows the common rotation by a factor of 442 so you can follow it. The phase differences and decay use the simulated measurement time. The voltage inset shows a 3 ms window at the actual model frequency. Film grain affects only the image.

We used the [1 Hz toroid scenario](../ppm-20km.md#the-proposed-ppm). Its timing budget is 420 ms for polarisation, 500 ms to record and 80 ms for switching and processing. The relaxation times are model inputs. The proposed toroid still needs bench measurements.

```text
T₁ = 0.462 s                    T₂* = 0.341 s
A₀ = 1 − exp(−0.420 / T₁)
f  = 0.04257638543 × B          (Hz for B in nT)
V(t) = A₀ exp(−t / T₂*) cos(2π f t)
```

At each station we add the mapped anomaly to an illustrative 43,000 nT background. All readings on a route share a normally distributed offset with a standard deviation of 30 nT. Each also has an independent Gaussian error of 5, 15 or 30 nT, depending on the setting. These are effective field errors. We apply them before forming the voltage trace and add no further electronic noise.

The [receiver model](engine.js) samples 4,096 voltage values at 8,192 Hz. It estimates frequency by fitting the recurrence for a damped sinusoid with known decay time. We subtract the illustrative background before matching. The close-up slows down the final reading. We run the same calculation for every station and pass the recorded values to the search without drawing new errors.

## What the probabilities mean

The matcher knows the relative path and its orientation. It never receives the true start. Every 200 m translation inside the map starts with equal weight. The animation draws a subset of paths for legibility. The calculation checks them all.

For a possible start, subtract the predicted field from each reading to get residuals. Allow an unknown constant offset by subtracting their running mean. At each step we normalise the resulting likelihoods over the grid. This is equivalent to integrating over a flat prior for the offset at fixed noise.

```text
rᵢ = readingᵢ − map(start + displacementᵢ)
weight(start) = exp[−Σ(rᵢ − mean(r))² / (2σ²)]
```

With one observation all starts are tied. White dots show the smallest group of starts containing at least 95% of the posterior mass, including ties. The amber path has the highest probability. The amber curve on the graph includes the fitted offset. The actual path reappears in white at the end.

## How often did the right cell win?

We tried 1,000 generated paths per row and used the same paths and noise draws across each row. The entries count exact grid matches out of 1,000, including every miss.

| Readings | 5 nT | 15 nT | 30 nT |
| ---: | ---: | ---: | ---: |
| 20 | 998 | 813 | 406 |
| 30 | 999 | 928 | 634 |
| 40 | 1,000 | 975 | 792 |

At the default setting, 752 results put at least 95% probability on a single start. Four of those starts were wrong. The map, path and heading assumptions make this an easier problem than flying. Even a perfect grid match tells us nothing about sub-cell accuracy. The [longer replays](../locking.md) include motion uncertainty, missed readings and map errors.

## Reproducing the checks

Run these commands from the repository root with Node 18 or later and Python 3.

```sh
node studies/investor_visuals/check_field_lab.cjs 1000
python3 studies/investor_visuals/field_lab_package.py
```

The [test](../../studies/investor_visuals/check_field_lab.cjs) checks the camera position at each station, the field values, the recording passed to the search, waveform recovery, probability normalisation, constant offsets and the effect of withholding later samples. The [packager](../../studies/investor_visuals/field_lab_package.py) embeds the code and images in a single offline HTML file.

[Survey extraction](../../studies/investor_visuals/field_lab_survey.py) · [Terrain registration](../../studies/investor_visuals/field_lab_land.py) · [Survey margin](../../studies/investor_visuals/field_lab_context.py) · [Flight camera](flight.js) · [Blueprint](../../studies/investor_visuals/field_lab_blueprint.py) · [Ray tracer](../../studies/investor_visuals/field_lab_ray.cpp) · [Aircraft](../../studies/investor_visuals/field_lab_airframe.cpp) · [Winding close-up](../../studies/investor_visuals/field_lab_lens.cpp) · [Spin packets](spins.js) · [Animation](sequence.js) · [README preview](../../studies/investor_visuals/field_lab_teaser.cjs)

The web player starts with a [compact set of frames](../../studies/investor_visuals/field_lab_preview.cjs) while it loads the full images. Both versions use the same survey grid, elevation data and readings. The offline download includes the full images.

The original GSI survey and CAD files stay on the design computer.
