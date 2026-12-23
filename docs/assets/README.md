# Films and figures

[Project](../../README.md) · [Measurements and methods](../README.md) · [Original file records](../evidence/provenance.json)

The README uses lossless WebP copies of selected plots and GIFs. The [verification script](../../pages/inline_media.py) checks each frame, its timing and the loop count against the originals.

## Animations

| Film | What’s on screen | Source |
| --- | --- | --- |
| [Earth’s field](rf-field.webp) | An illustration of the large-scale field around Earth | [Still](rf-field-still.webp) · [Coastline credit](../evidence/rf-gshhg-notice.txt) |
| [Searching the map](gsi-sequence.webp) | A simulated sequence on the GSI grid with a known path | [Search and assumptions](../gsi-sequence.md) |
| [Proton precession](ppm-precession.mp4) | A waveform reconstructed from the frequency and decay time of one recorded reading | [Signal model](../ppm-notes.md#the-animation) |
| [Calibration fit](rf-fit.webp) | A search drawn over a slice of the fitted eight-parameter objective | [Fit and solver](../field-notes.md#reading-the-animation) |
| [PETG-CF print](ppm-petg-cf-fit.mp4) | A test part for the smaller PPM | [Coil former](rf-former.png) |
| [20 km replay](ppm-20km.mp4) | One route above, errors across all 500 simulated flights below | [Models and results](../ppm-20km.md) |
| [Magnetic map matching](field-lab.webp) | A toroid measurement and a search on the GSI map | [Interactive version and methods](../field-lab/README.md) |

### How magnetic matching works

[Video](how-it-works.mp4) · [GIF](how-it-works-preview.gif)

The satellite view gives way to a surface whose height represents magnetic field strength. The survey is real. The aircraft and readings are simulated. The percentage on screen shows how many candidate places still fit the sequence.

### Finding position after a lost start

[Video](lost-start.mp4) · [GIF](lost-start-preview.gif) · [Still](lost-start-still.jpg)

Three selected simulations begin with large position errors over GSI Block 8. The overview and close-up show the true track, dead reckoning, the magnetic estimate and the search probability in each 200 m cell. The lower plots show when tracking begins and how far the estimate is from the simulated aircraft. The reference height is 80 m.

The original clip compresses several minutes into 30 seconds. We don’t have the run configuration or a complete set of scores for these examples, so we keep them separate from the longer comparisons.

### Flight 47 calibration

[Original 4K film](tl-calibration.mp4) · [Preview](tl-calibration-preview.gif) · [Poster](tl-calibration-poster.jpg)

In this earlier view, the right panel shows 160 conditional refits of the training recording. The gold paths illustrate gradient descent. We solved the actual fit by ridge regression. The [filtered results](../clean-site.md) in the film use an 8 Hz low-pass filter. The [main plot](vector-flight.png) uses every original pair of readings.

### Survey-wide run

[Video](survey-simulation.mp4) · [Frame at 24 seconds](survey-simulation-poster.png)

This earlier film shows 200 simulated flights over Block 8. The displayed endpoint medians are 744 m for dead reckoning and 12 m with magnetic updates. We lack the run table and configuration for that film. We use the [documented replays](../ppm-20km.md) for comparisons.

### Earlier sensor comparison

[Video](navigation.mp4) · [GIF](navigation-preview.gif) · [Renderer](../../studies/ppm_speed_study/presentation_animation.py)

Trial 0 in `set2` covered 10 km at 25 m/s. The animation compresses 400 simulated seconds into 32 seconds. The 50 m search grid updates every ten simulated seconds while the path moves between updates. Both PPM-Lite and the proposed 1 Hz toroid finished about 297 m from the true position in this example. The simulation omitted aircraft interference.

The confidence display shows how much probability the model placed near its own estimate. To see how often an apparently precise estimate was wrong, read the [later lock study](../locking.md).

## Figures and tables

### Hardware photographs and terrace maps

[Assembled PPM](ppm-complete.jpg) · [Circuit board](ppm-board.jpg) · [Powered board](ppm-pcb.jpg) · [Terrace walk](terrace-ppm-route.png) · [Terrace climbs](terrace-climbs.png) · [F450 mount](f450-boom.jpg) · [Wiring](drone-setup.jpg)

The [hardware notes](../hardware.md) describe the setup. The [open plot](ppm-field-3d.png) uses station spacings. The [plane residual](ppm-detrended-3d.png) and [car correction](ppm-ground-residual.png) use different models, explained in the [survey notes](../ppm-notes.md#outdoor-survey).

### Latest off-terrace flights

The [four-site gradient](flight-site-gradient.png) interpolates and extrapolates from four measurements at different heights. Compare the [location markers](flight44-47-site-map.png) with the [two-second intervals](flight44-47-high-altitude.png) and [site B height trace](flight45-field-height.png). The [selection criteria](../clean-site.md) explain the open marker at D and the use of C for calibration.

### GSI survey tracks

[Survey coverage](gsi-survey-tracks.png) · [Satellite, relief and field](same-ground-three-ways.png) · [10 km profile](rf-section.webp)

The aircraft flew lines about 300 m apart. The [short-flight protocol](../../studies/short_flight_study/PROTOCOL.json) describes the original 37.5 m grid and the 100 m working grid.

### Map-fill comparison

[One route over six versions of the map](map-fill-comparison.png) shows which samples were available, how each method filled the gaps and the uncertainty assigned to the neural prediction. The full map supplied the reference for scoring. [Study notes](../../studies/operational_gap_study/README.txt)

### Checkerboard training

[Learning curves](checkerboard-training.png) for both seeds show training loss falling after validation loss starts to rise. We chose checkpoints on validation data and reserved a separate geographic area for testing. [Experiment design](../../studies/checkerboard_study/METHOD.md)

### Static calibration transfer

[Static correction across flights](static-calibration-transfer.png) · [Selected intervals](flight37-selected-intervals.png) · [Calibration coefficients](../calibration.md) · [All three processing stages](rf-readings.png)

### Flight 43 measurements

[Individual readings and half-second means](flight43-measurements.png) · [Means by interval](../evidence/flight43-half-second-means.csv)

### Full TL transfer

The [full model](tl-transfer-failure.png) fitted on recording 37 made scatter worse on other flights. The vertical scale is logarithmic. The [comparison table](../evidence/tl-cross-flight-metrics.csv) includes all the model and phase combinations.

### Pooled residual transfer

The [pooled fit](tl-pooled-transfer.png) used recordings 41 and 42 and was checked on 37 and 43. The bars show how much the fit changed across 80 resamples of six-second calibration blocks. We held the model, regularisation and static calibration fixed.

[Transfer results](../evidence/tl-pooled-cross-flight-metrics.csv) · [Training comparisons](../evidence/tl-pooled-training-cv.csv) · [Resampling](../evidence/tl-pooled-bootstrap-transfer.csv)

### Processing differences

For these TL comparisons we interpolated to 40 Hz, filtered at 8 Hz and evaluated at 20 Hz. We fitted the 0.1–0.9 Hz band. [Both sets of readings](../field-notes.md#how-we-compared-the-recordings) show why the resulting standard deviations differ from those of the original samples.
