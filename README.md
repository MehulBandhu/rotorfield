# RotorField

**GSI magnetic maps, navigation simulations, and experiments on a small drone.**

Can a drone use the shape of the Earth's magnetic field to help work out where it is? I'm working through that question with survey maps, simulations, sensor experiments, and real flights.

The work brings together Geological Survey of India (GSI) maps, simulations, a proton precession magnetometer, and multirotor flight recordings. Motors, wiring, orientation, height, and calibration all complicate the measurement. This repo keeps the runs and the decisions together.

![Satellite imagery, terrain, and a magnetic-map view](docs/figures/same-ground-three-ways.png)

Satellite imagery, terrain, and magnetic field: three views used to introduce the mapping work. The satellite credit is retained in the image.

**Read through:** [Hardware and terrace survey](#hardware-and-terrace-survey) · [GSI maps](#the-gsi-map) · [Simulation](#a-simulated-run-in-motion) · [Calibration](#calibration-and-parameters) · [Flights](#real-flight-recordings)

## Hardware and terrace survey

I designed the PCB for a proton precession magnetometer (PPM) and used the PPM to map the magnetic field on the terrace. Its measurements agreed with the drone magnetometer readings in those tests. The paired readings and their differences still need to be added here.

![The multirotor test setup, showing the boom and wiring](docs/figures/drone-setup.jpg)

The multirotor test setup. The boom and wiring are visible; the flight-analysis records use an MMC5983MA magnetometer. The PPM terrace measurements are a separate set of observations.

![PPM terrace field map with a numbered path and field values](docs/figures/terrace-ppm-route.png)

Terrace field map from PPM measurements, with a numbered path marked over it. Distances are in metres and field values are in nT.

<details>
<summary>The PPM board and another terrace-map view</summary>

![The PCB I designed for the proton precession magnetometer, under red lighting](docs/figures/ppm-pcb.jpg)

PCB I designed for the PPM, photographed under red lighting.

![Terrace PPM field plotted by row and station relative to 41905 nT](docs/figures/terrace-ppm-relative-field.png)

Another supplied terrace-survey view, plotted by row and station. Its colours show field relative to 41,905 nT. The row and station labels are indices, rather than metre coordinates.

</details>

More setup details are in the [hardware record](docs/hardware.md).

## The GSI map

![GSI Block-8 survey coverage and an eight-kilometre detail of recorded survey tracks](docs/figures/gsi-survey-tracks.png)

The reference is the GSI Block-8 magnetic survey. The saved survey notes describe main lines about 300 m apart, tie lines about 3 km apart, and a nominal survey height of 80 m above ground. These are the survey aircraft's tracks, not the drone's flights.

The native gradient-enhanced grid has 37.5 m cells. Different experiments use different working grids: the short-flight study uses a 100 m reprojection and the checkerboard study uses 200 m cells. Cell spacing does not establish independent measurement resolution. The survey is not a validated map at the drone's low flight height.

![A survey patch, sparse samples, three map fills, and assigned neural-fill uncertainty](docs/figures/map-fill-comparison.png)

One preselected simulation route, shown over the full reference, deliberately sparse observations, linear fill, Gaussian fill, neural fill, and assigned fill uncertainty. This asks two separate questions: how well can missing field values be predicted, and does using those predictions help position tracking? The full field is available for scoring, not supplied to a navigator using a sparse map.

## A simulated run in motion

[![Survey-wide simulation showing routes and endpoint-error distributions](docs/media/survey-simulation-poster.png)](docs/media/survey-simulation.mp4)

[Watch the 48-second video](docs/media/survey-simulation.mp4). It shows 200 simulated flights over the GSI map and the endpoint-error distributions for dead reckoning and magnetic navigation. The animation labels the reference height as 80 m. This is a separate simulation from the short-flight study using measured aircraft variation below.

<details>
<summary>Earlier sensor-comparison animation</summary>

[![Animated replay comparing two simulated sensor cases on the GSI map](docs/media/navigation-preview.gif)](docs/media/navigation.mp4)

An earlier 10 km run at 25 m/s comparing PPM-Lite with a proposed 1 Hz toroid. It ends about 297 m from truth. Its displayed “model confidence” is posterior concentration, rather than a verified probability of an accurate fix. Platform interference is excluded and the proposed toroid remains unbuilt. [Animation notes](docs/media/README.md).

</details>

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

![Short-flight simulation endpoint errors for IMU-only and magnetic-plus-IMU estimates](docs/figures/short-flight-results.png)

Known-launch short-flight simulations: median endpoint error and the 10–90% range across ten routes per category. Both estimates accumulate substantial error under this scenario. The shaded distance indicates the approximate normal out-and-back allowance; longer routes are stress tests. These simulations did not establish reliable 100 m navigation and return.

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
| TL residual and current terms | Eligible portions of Flights 41 and 42 | Source-flight validation; Flights 37 and 43 excluded from fitting |
| Map-fill error scales and correlations | Six separate development patches | Geographic residual checks; navigation validation remains separate |
| Neural checkpoint | Validation loss | Geographic test data do not choose the checkpoint |
| Sensor noise, IMU residuals, and some priors | A mixture of recordings, specifications, and explicit engineering scenarios | Sensitivity studies; assumptions stay labelled |

![Measured and static-calibrated field traces using parameters fitted only on Flight 38](docs/figures/static-calibration-transfer.png)

The static calibration is frozen before applying it to Flights 37 and 39. It changes the field traces substantially, but remaining variation and mean shifts require investigation. The green Flight 39 interval is a descriptive plateau, not a motion-qualified quiet measurement. The calibration retains the nominal overall gain; it does not establish absolute field accuracy.

The [calibration record](docs/calibration.md) includes the actual offset vector, matrix, validation results, and links to the saved model and parameter tables.

## Real flight recordings

![Flight 43 magnetic readings, showing native samples and half-second averages](docs/figures/flight43-measurements.png)

Flight 43, about 60–82 seconds into the recording. Grey shows individual readings after the fixed Flight 38 static calibration; orange shows non-overlapping half-second means. The segment was selected by height and duration, without looking for low magnetic scatter. Averaging reduces the rapid variation but leaves the slower change. This is a measured flight signal, not a navigation result or an isolated sensor-noise measurement.

The aircraft has flown and collected data. Reliable navigation using magnetic measurements has **not** been demonstrated in flight.

The [hardware record](docs/hardware.md) includes the aircraft and PPM board photographs. Exact mounting measurements, setup versions, and the original walking-test notes still need to be recorded alongside the runs.

## Three things that changed the approach

**More readings did not automatically mean a better sensor.** In the timing studies, higher sample rates came with higher assumed noise. The result depended on that tradeoff, the map, and the motion estimates. There is no measured device winner.

**A more complex calibration could transfer badly.** The full TL model fitted on Flight 37 increased observed scatter on other flights. A later residual model fitted on Flights 41 and 42 gave smaller changes: on Flight 43, standard deviation went from 69.5 to 62.2 nT; on Flight 37, from 99.4 to 98.1 nT. Lower scatter alone does not establish a more accurate field measurement.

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
| [The experiment journey](docs/journey.md) | The questions, failed approaches, and evidence behind the current direction |
| [Hardware](docs/hardware.md) | PPM board, terrace measurements, and the aircraft setup |
| [Calibration](docs/calibration.md) | Fitted parameters, validation, and simulation assumptions |
| [Repository map](docs/repository.md) | Where each study lives and how to read it |
| [Reproducing the work](docs/reproducing.md) | What can be inspected from this checkout and what needs the original inputs |
| [Figure sources](docs/figures/README.md) | Captions, source files, processing differences, and hashes |
| [Private GitHub setup](docs/github.md) | First upload, privacy verification, and future updates |

## Next

Add the paired PPM and drone readings, the terrace survey procedure, and the setup changes between flights. Then test the frozen calibration on a fresh recording with an independent field reference. Keep the unsuccessful runs alongside the improvements.

The research source is grouped under `studies/`; `docs/` holds the story and selected evidence. Raw logs, survey snapshots, model checkpoints, and bulk generated outputs stay local by default; selected figures and summary tables are under `docs/`.

AI tools have assisted with code, analysis, and documentation. The linked records distinguish physical measurements, simulation assumptions, and exploratory fits.
