# RotorField

**GSI magnetic maps, navigation simulations, and experiments on a small drone.**

[![How magnetic matching works, animated over real survey data](docs/media/how-it-works-preview.gif)](docs/media/how-it-works.mp4)

[Watch the 40-second explanation](docs/media/how-it-works.mp4). A few magnetic readings can fit many places; a longer pattern can narrow the search. The animation uses real survey data with a simulated flight. Surface height represents magnetic field strength, not terrain elevation.

Can a drone use the shape of the Earth's magnetic field to help work out where it is? I'm working through that question with survey maps, simulations, sensor experiments, and real flights.

The work brings together Geological Survey of India (GSI) maps, simulations, a proton precession magnetometer, and multirotor flight recordings. Motors, wiring, orientation, height, and calibration all complicate the measurement. This repo keeps the runs and the decisions together.

**Read through:** [Lost-start simulation](#finding-position-after-a-lost-start) · [Hardware and terrace survey](#hardware-and-terrace-survey) · [Flight results](#latest-off-terrace-flights--3-december-2026) · [GSI maps](#the-gsi-map) · [Calibration](#calibration-and-parameters)

## Finding position after a lost start

[![Three simulated flights finding position after a lost start](docs/media/lost-start-preview.gif)](docs/media/lost-start.mp4)

[Watch the 30-second animation](docs/media/lost-start.mp4). Three simulated flights start with a large position error. The animation follows the magnetic search, the position estimate, and dead reckoning over the GSI Block-8 map. These are selected simulation replays, not measured flight results. [Animation notes](docs/media/README.md#finding-position-after-a-lost-start).

<details>
<summary>Earlier survey-wide simulation</summary>

[![Survey-wide simulation showing routes and endpoint-error distributions](docs/media/survey-simulation-poster.png)](docs/media/survey-simulation.mp4)

[Watch the 48-second video](docs/media/survey-simulation.mp4). It shows 200 simulated flights over the GSI map and the endpoint-error distributions for dead reckoning and magnetic navigation. The animation labels the reference height as 80 m. This is a separate simulation from the short-flight study using measured aircraft variation below.


</details>

<details>
<summary>Earlier sensor-comparison animation</summary>

[![Animated replay comparing two simulated sensor cases on the GSI map](docs/media/navigation-preview.gif)](docs/media/navigation.mp4)

An earlier 10 km run at 25 m/s comparing PPM-Lite with a proposed 1 Hz toroid. It ends about 297 m from truth. Its displayed “model confidence” is posterior concentration, rather than a verified probability of an accurate fix. Platform interference is excluded and the proposed toroid remains unbuilt. [Animation notes](docs/media/README.md).

</details>

## Hardware and terrace survey

I designed the PCB for a proton precession magnetometer (PPM) and used the PPM to map the magnetic field on the terrace. Its measurements agreed with the drone magnetometer readings in those tests. The paired readings and their differences still need to be added here.

<img src="docs/figures/drone-setup.jpg" alt="The multirotor test setup, showing the boom and wiring" width="480">

The multirotor test setup. The boom and wiring are visible; the flight-analysis records use an MMC5983MA magnetometer. The PPM terrace measurements are a separate set of observations.

![PPM-Lite Rev A board I designed](docs/figures/ppm-board.jpg)

The PPM-Lite Rev A board I designed for the instrument.

<img src="docs/figures/ppm-complete.jpg" alt="The complete PPM, with its sensor assembly and control box" width="480">

The complete PPM, with the sensor assembly and control box.

![The PCB I designed for the proton precession magnetometer, under red lighting](docs/figures/ppm-pcb.jpg)

PCB I designed for the PPM, photographed under red lighting.

![PPM terrace field map with a numbered path and field values](docs/figures/terrace-ppm-route.png)

Terrace field map from PPM measurements, with a numbered path marked over it. Distances are in metres and field values are in nT.

More setup details are in the [hardware record](docs/hardware.md).

## Latest off-terrace flights — 3 December 2026

Flights 44–47 moved the tests off the terrace. I fitted an eight-term residual Tolles–Lawson correction on Flight 47, keeping the Flight 38 static calibration fixed, then checked it on Flights 44 and 45 without refitting or aligning their means.

![Two-kilometre square map showing four flight sites and their selected high-altitude corrected field averages](docs/figures/flight44-47-site-map.png)

One marker per site, positioned by GPS. The labels give the average corrected field in the highest stable two-second window for Flights 44, 45, and 47. Flight 46 uses its highest candidate, marked with a diamond because the aircraft was moving. Red is higher field; blue is lower. The full-square colour fill estimates between and beyond these four averages, collected at different heights. [Values and method](docs/clean-site.md#four-locations-with-gps).

![Four flight comparisons showing raw readings, static-plus-TL corrected readings, and their distributions at the selected altitude](docs/figures/flight44-47-high-altitude.png)

Each flight has raw readings above and static-plus-TL corrected readings below, with distributions on the right. The axes retain the actual field values; each row has its own scale. Flight 46 shows its highest candidate, which failed the motion screen. The blue readings include both calibration steps, so this raw-to-corrected change is not the effect of TL alone.

| Evaluation flight | Static baseline SD | With the Flight 47 correction |
| --- | --- | --- |
| Flight 44 | 52.8 nT | **16.2 nT** |
| Flight 45 | 14.5 nT | **13.0 nT** |

These comparisons use the same powered samples above 10 m, with the same offline 8 Hz filtering. They show reduced within-flight scatter, not independently measured absolute accuracy. The recordings had already been examined, so this is a retrospective transfer check.

[Results, field traces, and methods](docs/clean-site.md). Earlier terrace experiments remain below and in the journey.

## Real flight recordings

![Flight 45 corrected scalar field averages and measured lidar clearance](docs/figures/flight45-field-height.png)

Flight 45 at the off-terrace site. The field is corrected sample by sample with the frozen Flight 47 residual model, then averaged into non-overlapping 1 s and 5 s bins. Blue bars show within-bin sample SD; they are not accuracy bounds. The lower panel keeps the measured lidar clearance visible. This native-scalar averaging differs from the 8 Hz convention in the transfer table above.

<details>
<summary>Earlier terrace recording: Flight 43</summary>

![Flight 43 magnetic readings, showing native samples and half-second averages](docs/figures/flight43-measurements.png)

Flight 43, about 60–82 seconds into the recording. Grey shows individual readings after the fixed Flight 38 static calibration; orange shows non-overlapping half-second means. The segment was selected by height and duration, without looking for low magnetic scatter. Averaging reduces the rapid variation but leaves the slower change. This is a measured flight signal, not a navigation result or an isolated sensor-noise measurement.

</details>

The aircraft has flown and collected data. Reliable navigation using magnetic measurements has **not** been demonstrated in flight.

The [hardware record](docs/hardware.md) includes the aircraft and PPM board photographs. Exact mounting measurements, setup versions, and the original walking-test notes still need to be recorded alongside the runs.

## The GSI map

![GSI Block-8 survey coverage and an eight-kilometre detail of recorded survey tracks](docs/figures/gsi-survey-tracks.png)

The reference is the GSI Block-8 magnetic survey. The saved survey notes describe main lines about 300 m apart, tie lines about 3 km apart, and a nominal survey height of 80 m above ground. These are the survey aircraft's tracks, not the drone's flights.

The native gradient-enhanced grid has 37.5 m cells. Different experiments use different working grids: the short-flight study uses a 100 m reprojection and the checkerboard study uses 200 m cells. Cell spacing does not establish independent measurement resolution. The survey is not a validated map at the drone's low flight height.

![A survey patch, sparse samples, three map fills, and assigned neural-fill uncertainty](docs/figures/map-fill-comparison.png)

One preselected simulation route, shown over the full reference, deliberately sparse observations, linear fill, Gaussian fill, neural fill, and assigned fill uncertainty. This asks two separate questions: how well can missing field values be predicted, and does using those predictions help position tracking? The full field is available for scoring, not supplied to a navigator using a sparse map.

## The experiments

| Study | Runs or comparisons | What it asks |
| --- | --- | --- |
| [Checkerboard reconstruction](studies/checkerboard_study/METHOD.md) | Two fresh network seeds; training, validation, and geographic test windows | Does learning transfer beyond the fitted examples and mask pattern? |
| [Operational sparse-map study](studies/operational_gap_study/README.txt) | 100 paired simulated routes across four reserved patches | Do neural, Gaussian, or linear map fills help relative to leaving gaps empty? |
| [PPM timing and speed](studies/ppm_speed_study/DECISIONS.md) | 1,296 initial tracking simulations across six speeds and nine sensor cases | How do recording time, cadence, noise, and motion interact? |
| [PPM stress extension](studies/ppm_speed_study/README.md) | 42,400 simulations and controls | What changes under shared aiding, dropouts, rotation, and acquisition controls? |
| [Short-flight study](studies/short_flight_study/README.txt) | 180 random routes, 0.5–5 km, plus follow-up tests | How does variation measured on the aircraft affect the navigation model? |
| [Physical recordings](docs/hardware.md) | Calibration, flight comparisons, and retrospective TL fits | Does a fitted correction still help on another recording? |

Counts describe different experiment designs, not independent surveys or the number of physical flights.

<details>
<summary>Training curves and the overfitting check</summary>

![Training and geographic validation loss for two fresh checkerboard networks](docs/figures/checkerboard-training.png)

The fixed-bank training loss keeps improving after the best validation checkpoint. Both seeds show late overfitting in this controlled experiment. Checkpoints were selected on validation rather than on the geographic test scores. This does not retrospectively diagnose every earlier model.

</details>

## Calibration and parameters

There are several different kinds of parameter here. A fitted sensor offset, a map-error model learned from development patches, and an assumed IMU bias do not carry the same evidence.

| Parameter group | Where it comes from | How it is checked |
| --- | --- | --- |
| Static sensor offset and shape matrix | 5,300 paired samples from Flight 38 | Blocked time validation, orientation splits, and transfer to other recordings |
| Current eight-term TL residual | Eligible portions of Flight 47 | Source-only validation; transfer checked on Flights 44 and 45 |
| Map-fill error scales and correlations | Six separate development patches | Geographic residual checks; navigation validation remains separate |
| Neural checkpoint | Validation loss | Geographic test data do not choose the checkpoint |
| Sensor noise, IMU residuals, and some priors | A mixture of recordings, specifications, and explicit engineering scenarios | Sensitivity studies; assumptions stay labelled |

![Measured and static-calibrated field traces using parameters fitted only on Flight 38](docs/figures/static-calibration-transfer.png)

The static calibration is frozen before applying it to Flights 37 and 39. It changes the field traces substantially, but remaining variation and mean shifts require investigation. The green Flight 39 interval is a descriptive plateau, not a motion-qualified quiet measurement. The calibration retains the nominal overall gain; it does not establish absolute field accuracy.

The [calibration record](docs/calibration.md) includes the current Flight 47 candidate, earlier fits, offset vector, matrix, and validation results.

## Three things that changed the approach

**More readings did not automatically mean a better sensor.** In the timing studies, higher sample rates came with higher assumed noise. The result depended on that tradeoff, the map, and the motion estimates. There is no measured device winner.

**Calibration has to transfer.** The earlier full TL model fitted on Flight 37 increased scatter on other flights. A pooled Flight 41/42 residual made modest improvements. The newer, simpler eight-term Flight 47 residual reduced scatter on both off-terrace evaluation flights. Keeping those comparisons together makes the change in approach visible.

<details>
<summary>Compare the unsuccessful full TL transfer with the pooled residual candidate</summary>

![Full Flight 37 TL candidate transfers poorly](docs/figures/tl-transfer-failure.png)

![Pooled residual candidate makes modest changes on Flights 37 and 43](docs/figures/tl-pooled-transfer.png)

These use identical samples within each comparison. They show observed scatter, not error against an independent field reference. The full-model plot uses a logarithmic vertical axis. The pooled error bars are conditional resampling sensitivity. [Methods and tables](docs/figures/README.md).

</details>

**Uncertainty changed the interpretation.** An earlier map-gap harm boundary could be reproduced by an oracle control using correct map values with the same uncertainty handling. That redirected the work toward checking the estimator and its uncertainty model. [The journey](docs/journey.md) keeps that failure alongside the later experiments.

## Start here

```text
README.md    Project overview
docs/        Journey, hardware, calibration, figures, and evidence
studies/     Research source grouped by experiment
```

| Read | What it contains |
| --- | --- |
| [Latest off-terrace results](docs/clean-site.md) | Four GPS locations, field averages at the highest usable altitude, calibration, and animation |
| [The experiment journey](docs/journey.md) | The questions, failed approaches, and evidence behind the current direction |
| [Hardware](docs/hardware.md) | PPM board, terrace measurements, and the aircraft setup |
| [Calibration](docs/calibration.md) | Fitted parameters, validation, and simulation assumptions |
| [Repository map](docs/repository.md) | Where each study lives and how to read it |
| [Reproducing the work](docs/reproducing.md) | What can be inspected from this checkout and what needs the original inputs |
| [Figure sources](docs/figures/README.md) | Captions, source files, processing differences, and hashes |
| [GitHub setup](docs/github.md) | Initial setup, visibility, and future updates |

## Next

Add a prospective test of the frozen Flight 47 calibration with an independent field reference, alongside the paired PPM/drone readings and the terrace survey procedure. Keep the unsuccessful runs alongside the improvements.

The research source is grouped under `studies/`; `docs/` holds the story and selected evidence. Raw logs, survey snapshots, model checkpoints, and bulk generated outputs stay local by default; selected figures and summary tables are under `docs/`.

AI tools have assisted with code, analysis, and documentation. The linked records distinguish physical measurements, simulation assumptions, and exploratory fits.
