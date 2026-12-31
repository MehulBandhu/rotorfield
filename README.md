# RotorField

Can a drone use Earth’s magnetic field to tell how far it’s drifted?

<!-- repository-only -->
[Open the interactive version ↗](https://mehulbandhu.github.io/rotorfield/)

<div><a href="https://mehulbandhu.github.io/rotorfield/"><picture>
  <source media="(prefers-reduced-motion: reduce) and (prefers-color-scheme: light)" srcset="docs/assets/overview-still-light.webp">
  <source media="(prefers-reduced-motion: reduce)" srcset="docs/assets/overview-still.webp">
  <source media="(prefers-color-scheme: light)" srcset="docs/assets/overview-light.webp">
  <img align="right" width="28%" src="docs/assets/overview-dark.webp" alt="Earth’s field, the magnetometers, the drone, a survey, a neural network and the fixed-wing aircraft. Open the interactive version.">
</picture></a></div>
<!-- /repository-only -->

1. [Why magnetics? And what is this sorcery?](#earths-magnetic-field-and-magnetic-sensing)
2. [Our proton precession magnetometer prototype works!](#1-building-our-first-magnetometer)
3. [How we reduced magnetic interference from the drone](#how-much-of-the-field-came-from-the-drone)
4. [We’re miniaturising the PPM.](#6-making-the-ppm-smaller) [Play with the simulation](https://mehulbandhu.github.io/rotorfield/docs/field-lab/) (it’s very good!)
5. [Can a neural network come to our rescue?](#where-do-we-go-next)
6. [We’re moving! Here’s the timeline.](#more-work-in-progress)

<!-- repository-only -->
<br clear="right">
<!-- /repository-only -->

We mapped the field on foot, then flew the drone over four sites. Our 10 km and 20 km navigation runs are simulations.

## Updates

<p align="center"><a href="docs/assets/ppm-lite-receiver.webp"><img src="docs/assets/ppm-lite-receiver.webp" width="49%" alt="CAD render of the PPM-Lite receiver we built for ground surveys"></a> <a href="docs/assets/orca-carrier-exploded.webp"><img src="docs/assets/orca-carrier-exploded.webp" width="49%" alt="Exploded CAD view of the proposed ORCA carrier, compute module and heat sink"></a></p>

We built the PPM-Lite receiver on the left and used it to [map 50 points on foot](#4-mapping-the-field-on-foot).

On the right is our design for the ORCA carrier. We’ve laid out three boards for magnetic sensing, flight control and vision. We still need to build and test them.

### We cut the polarisation time by 73%!

We added copper sulphate to the water in our ground magnetometer and cut the polarisation time from 3 seconds to 0.8 seconds. The field reading still agreed with what we’d measured using distilled water alone. Yayy!

<a href="docs/assets/ppm-copper-sulphate.webp"><img src="docs/assets/ppm-copper-sulphate.webp" width="100%" alt="One copper sulphate reading after switch-off. The recorded signal and fitted oscillations show a peak near 1,756 Hz and a fitted decay time of 0.14 seconds."></a>

We want to try TEMPOL next!

*It’s all about energy levels and transitions.*

## Earth’s magnetic field and magnetic sensing

<picture>
  <source media="(prefers-reduced-motion: reduce)" srcset="docs/assets/rf-field-still.webp">
  <img src="docs/assets/rf-field.webp" alt="Moving lines around Earth illustrate the shape of its magnetic field.">
</picture>

Moving liquid iron in Earth’s outer core generates most of the field. Magnetic minerals in the rocks of the crust make it slightly stronger in some places and weaker in others. We call these local departures from the background field magnetic anomalies.

Carry a magnetometer across a field and you might see the same reading in hundreds of places. How many of them give you the same sequence of rises and dips?

### Matching a sequence to a map

We picked a 1 km square on a magnetic map from the Geological Survey of India (GSI). We simulated 25 noisy readings along five passes, then hid the location. We kept the shape and direction of the path.

There were 10,201 possible places to put the square. After each reading, we used [Bayes’ rule](docs/gsi-sequence.md) to update the probability of each one.

<picture>
  <source media="(prefers-reduced-motion: reduce)" srcset="docs/assets/gsi-sequence.png">
  <img src="docs/assets/gsi-sequence.webp" alt="Candidate locations narrow as simulated readings in turquoise follow the map prediction in white.">
</picture>

The gold dots together account for at least 95% of the probability. After eight readings, 39 dots remained and the wrong place was in the lead. After twelve, only one remained. It was the square we’d picked.

We chose a patch where the field changes sharply. The path was known exactly and the readings came from the same map we searched. In flight, the path itself is one of the things we have to work out.

## Navigation

We know where we took off and where we want to land. If a headwind slows us down, the flight plan can tell us when we expected to reach the next turn. How do we know when we actually get there?

[![A satellite view changes into a magnetic map of the same ground, followed by a simulated flight.](docs/assets/inline/how-it-works-preview.webp)](docs/assets/how-it-works.mp4)

The surface rises where the survey recorded a stronger field. We simulated the flight and its readings.

### Getting from A to B

Before takeoff, we load a magnetic map. In flight, the accelerometers and gyroscopes in the inertial measurement unit (IMU) help us estimate how far we’ve moved. Visual-inertial odometry (VIO) also uses a camera to track features on the ground.

We can compare the magnetic readings with what the map predicts along nearby paths. A good match gives us a position estimate to carry into the next step. A flight controller could then use that estimate to steer towards the next waypoint. So far we’ve flown the drone to collect readings. We haven’t used magnetic fixes to steer it yet.

### Three challenges

- Drift in the motion estimate can put us on the wrong part of the map.
- Nearby paths can differ by only a few nanotesla (nT). The sensor has to resolve that difference.
- The motors, wiring and airframe produce their own magnetic field, which changes as the drone turns or draws more current.

## Work so far

### 1. Building our first magnetometer

We wanted to measure changes smaller than a nanotesla on a small budget. A proton precession magnetometer (PPM) appealed to us because we could measure the field by counting cycles of a signal.

I designed the circuit board for PPM-Lite. Here’s the board, the electronics powered up and the assembled instrument.

<p align="center"><a href="docs/assets/ppm-board.jpg"><img src="docs/assets/ppm-board.jpg" width="44%" alt="PPM-Lite Rev A circuit board"></a> <a href="docs/assets/ppm-pcb.jpg"><img src="docs/assets/ppm-pcb.jpg" width="33%" alt="The wired PPM-Lite board with the red LEDs on"></a> <a href="docs/assets/ppm-complete.jpg"><img src="docs/assets/ppm-complete.jpg" width="18.5625%" alt="Assembled PPM-Lite sensor and control box"></a></p>

### 2. Getting a field reading

We pass a current through a coil around a hydrogen-rich liquid. The coil’s field gives the protons a small net alignment. When we switch off the current, their magnetic moments precess around Earth’s field, a little like the axis of a spinning top.

This motion induces a tiny alternating voltage in the coil. The stronger the field, the faster the oscillations. As the spins fall out of step, the voltage fades.

<picture>
  <source media="(prefers-reduced-motion: reduce)" srcset="docs/assets/ppm-precession.png">
  <img src="docs/assets/ppm-precession.webp" alt="Groups of spins spread apart as the combined magnetic moment shrinks. The voltage oscillates at a steady frequency while its amplitude falls.">
</picture>

The teal arrow shows the combined motion of the spins. The voltage peaks get smaller but stay 560.72 µs apart. That’s 1,783.42 Hz, which gave us a reading of 41,888 nT.

We reconstructed the waveform from the frequency and decay time in our log. The upper graph shows three cycles at a time. The lower one shows a full second of decay.

[Full animation](docs/assets/ppm-precession.mp4) · [Signal reconstruction](docs/ppm-notes.md#the-animation)

### 3. Checking the measurements

If we put the sensor back in the same spot, how close do the readings come?

| PPM-Lite test | Pairs | Repeatability (1σ) |
| --- | ---: | ---: |
| Stationary simulation | 128 | 0.44 nT |
| Ground measurements | 5 | 0.32 nT |

The simulation assumed 0.5 nT of noise per reading. Five measured pairs gave us an early check on repeatability. We still need an independent reference to measure absolute accuracy.

[All five pairs and the calculation](docs/ppm-notes.md#repeatability)

### 4. Mapping the field on foot

We first took PPM-Lite up to the terrace. Later we carried it across an open plot, stopping at 50 points in five rows. The field grew stronger from left to right in every row. The span across the plot was 54.2 nT.

<img src="docs/assets/inline/ppm-field-3d.webp" width="100%" alt="The 50 measured points in white and the interpolated magnetic field rising across the plot.">

Each white dot is a measurement. The surface between the dots is interpolated. Its height shows field strength.

<details>
<summary>Our first map on the terrace</summary>

<img src="docs/assets/inline/terrace-ppm-route.webp" width="78%" alt="Numbered route across the terrace with the field measured by PPM-Lite.">

The terrace map uses metres. For the open plot we know the order and relative spacing of the stations, so we report distances there in grid spacings.

[Original terrace map](docs/assets/terrace-ppm-route.png) · [Instrument and survey notes](docs/hardware.md#terrace-measurements)

</details>

<details>
<summary>What remains after removing the overall slope?</summary>

We fitted a plane to all 50 readings and subtracted it. At the start of row three the field was 13.5 nT below that plane.

<img src="docs/assets/inline/ppm-detrended-3d.webp" width="100%" alt="Field relative to a fitted plane, showing a dip along the third row.">

The dip also appears in a [separate estimate that accounts for a parked car](docs/assets/ppm-ground-residual.png). The two corrections use different assumptions.

[Readings and correction notes](docs/ppm-notes.md#outdoor-survey)

</details>

#### Can we tell which line we walked?

We went back to the plot and walked the second row in reverse, from station 10 to station 1. We gave the matcher ten new readings and the original map. Could it tell where we’d walked?

<img src="docs/assets/inline/ppm-line-test.webp" width="100%" alt="The best fit crosses the second row at a slight angle. Two open circles mark readings flagged by the instrument.">

We walked at 180° on the grid. The best fit was 177°, with an average position error of 0.18 station spacings. The first two rows have almost the same magnetic profile. It was easier to tell which way we walked than which row we were on.

<details>
<summary>How certain was the match?</summary>

We tried about 22 million straight lines with evenly spaced stops. The model gave a 44% probability that all ten positions were within one station spacing of the true path. We kept both readings flagged by the instrument.

On a separate walk outside the grid, the matcher still put 80% of its probability on lines entirely inside it. We need the matcher to tell us when we’ve walked off the map.

[Survey and repeat walk](docs/evidence/ppm-row-walk.csv)

</details>

### 5. Flying with a vector magnetometer

PPM-Lite was too heavy for our F450. We bought a [three-axis MMC5983MA](docs/vector-sensor.md#sensor-noise), printed the mounts and put it at the end of a 60 cm carbon-fibre boom, away from the motors and power cables.

<p align="center"><a href="docs/assets/f450-boom.jpg"><img src="docs/assets/f450-boom.jpg" alt="Our F450 with the vector magnetometer mounted at the end of the boom." width="82%"></a></p>

#### Terrace has its own interference!

We flew twice above the same terrace. On both flights, the field was about 670 nT stronger at 20–25 m than at 3–6 m. For comparison, the entire plot we walked varied by just 54 nT.

<img src="docs/assets/inline/terrace-climbs.webp" width="100%" alt="Two terrace flights. From 0.5–3 m to 20–25 m the mean field rose on both flights. The standard deviation of one-second readings fell from 448 to 20 nT on the first and from 423 to 25 nT on the second.">

Each faint dot is one second of readings averaged together. The error bars show how much those averages varied within each height band. Close to the roof, including takeoff and landing, the spread was 423–448 nT. At 20–25 m it was 20–25 nT.

How much of that came from the building? We couldn’t tell exactly. The drone also moved sideways, tilted and drew different amounts of current. That’s why we went to an open site to measure the drone’s own interference.

[Flight data](docs/evidence/terrace-climbs.csv) · [How we calculated the spread](docs/field-evidence.md#terrace-height) · [How magnetic patterns fade with height](docs/field-evidence.md#height-model)

#### How much of the field came from the drone?

When the sensor turns in a uniform field, its X, Y and Z readings change but their combined magnitude should stay the same. Ours changed with each turn.

First we rotated the aircraft on the ground with the propellers off. We used those readings to correct offsets and differences between the three axes. Then we flew a series of turns and fitted an eight-term Tolles–Lawson (TL) model to the remaining interference.

<details>
<summary>How we fitted the eight coefficients</summary>

<picture>
  <source media="(prefers-reduced-motion: reduce)" srcset="docs/assets/rf-fit.png">
  <img src="docs/assets/rf-fit.webp" alt="Two views of the calibration error surface. A search converges on the set of coefficients used for the flight comparison.">
</picture>

The left panel shows a slice through the eight-dimensional fit. The right panel zooms in near the minimum. We drew the search to show the shape of the problem. We calculated the coefficients by ridge regression.

[How to read the animation](docs/field-notes.md#reading-the-animation) · [Fit and resampling checks](docs/clean-site.md#calibration-animation)

</details>

We held both corrections fixed and applied them to two earlier flights. Red shows the raw signal and blue the corrected signal, each relative to its own mean. The lower panels magnify the corrected traces 25 times.

<img src="docs/assets/inline/vector-flight.webp" width="100%" alt="Raw and calibrated field changes on two passes, with an enlarged view of the calibrated readings below.">

| Pass | Raw spread | Ground calibration | Ground + TL | Total reduction |
| --- | ---: | ---: | ---: | ---: |
| 19.65 s | 229.2 nT | 56.1 nT | 25.4 nT | 88.9% |
| 55.05 s | 840.0 nT | 22.8 nT | 21.9 nT | 97.4% |

Ground calibration did most of the work. TL reduced the remaining scatter by 54.7% on the first pass and just 3.9% on the second. These are standard deviations within each pass. A steady sensor can still have an offset.

<details>
<summary>Why the filtered results are different</summary>

The table uses every original pair of sensor readings. In a separate analysis we filtered the same intervals at 8 Hz. That removed some of the rapid variation. The two spreads after both corrections came down to 16.2 and 13.0 nT.

An earlier, more complex TL model actually made other flights worse. You can see that in the [transfer tests](docs/assets/README.md#full-tl-transfer).

[Filtered comparison](docs/clean-site.md) · [Earlier calibration attempts](docs/journey.md) · [Calibration parameters](docs/calibration.md)

</details>

[Sensor counts](docs/evidence/mmc5983ma-counts.csv) · [Raw and calibrated readings](docs/evidence/rf-readings.csv) · [Sensor settings](docs/vector-sensor.md)

#### What we measured at four flight sites

Sites A and B were about 100 m apart. Their two-second averages differed by 67 nT.

<img src="docs/assets/inline/flight-site-gradient.webp" width="100%" alt="Four flight locations with mean magnetic field, spread and height. An open circle marks the moving sample at D.">

Only the four markers are measurements. The colour between and beyond them is an estimate. The bars show one standard deviation around each mean, with the flight height underneath. We used C for the TL fit. At D the drone was moving too fast to pass our speed check, so we’ve shown it as an open circle.

The [nearest NGDR land stations](docs/vector-sensor.md#comparing-with-the-land-survey) showed the same broad north–south difference. The stations were 248–407 m away, and A and B shared one station.

Site B was about 22 m from our walking survey. At 16.2 m above ground the drone read 41,994.4 nT. On foot we averaged 41,899.5 nT. That 94.9 nT difference is larger than the entire variation we mapped on foot. We need readings at the same place and height to judge accuracy.

<details>
<summary>Choosing the two seconds at site B</summary>

We chose the highest two-second interval that passed the motion and height checks using flight telemetry alone. The highlighted interval contains 81 readings, 84–86 seconds into the recording.

<img src="docs/assets/inline/f450-site-b.webp" width="100%" alt="Corrected field and lidar clearance over the flight at B, highlighting the selected two seconds.">

[One-second means](docs/evidence/flight45-scalar-1s.csv) · [Selection criteria](docs/evidence/flight44-47-gps-method.json) · [All four flight traces](docs/assets/flight44-47-high-altitude.png)

</details>

[Four-site measurements](docs/evidence/flight44-47-sites.csv) · [Individual readings](docs/evidence/flight44-47-high-altitude-samples.csv)

#### What changed on the way back?

We flew the F450 about 26 m from takeoff and came back over much of the same ground. We expected to recognise the pattern in reverse.

<img src="docs/assets/inline/rf-transect.webp" width="100%" alt="The F450 track and field readings on the outward and return legs. The return leg was higher.">

The traces were different. Median height above takeoff rose from 5.6 m on the way out to 10.8 m on the way back. Position and motor current changed too. We couldn’t isolate how much of the change came from the ground.

[Track and readings](docs/field-notes.md#drone-map) · [Half-second samples](docs/evidence/rf-transect.csv)

#### Why we came back to the PPM

The vector sensor was light enough to fly. Even after calibration we saw 22–25 nT of scatter, while some changes on the walking map were only a few nanotesla.

On [100 simulated 10 km routes](docs/vector-sensor.md#navigation-simulation), median error fell from 327 m with motion alone to 49 m when we added magnetic readings with fluctuations from the two short passes. It rose to 675 m when we treated all the variation from the return flight as interference. That last test also counts real changes in height and location as noise.

We wanted the repeatability of PPM-Lite in a sensor small enough to fly and fast enough to take readings along the way.

### 6. Making the PPM smaller

Our new toroidal coil former is 51.2 mm across and 24.4 mm tall.

![Two views of the toroidal coil former for the miniature proton magnetometer.](docs/assets/inline/rf-former.webp)

We’re printing parts in PETG-CF to check the fit.

<picture>
  <source media="(prefers-reduced-motion: reduce)" srcset="docs/assets/ppm-petg-cf-poster.jpg">
  <img src="docs/assets/ppm-petg-cf-preview.webp" alt="Time-lapse of a PETG-CF test part being printed for the miniature PPM.">
</picture>

We’re aiming for one usable reading per second. We’ve tried [copper sulphate](#we-cut-the-polarisation-time-by-73) in the full-size magnetometer. Next we want to try TEMPOL. Both can shorten the wait between readings, but they can also shorten the signal we need to measure.

#### Can we find the path we flew?

Choose a path and set the noise. Press Measure to fly it. Every 250 m, the aircraft takes a magnetic reading. The last one slows down so you can see what happens inside the coil.

<div><a href="https://mehulbandhu.github.io/rotorfield/docs/field-lab/"><picture>
  <source media="(prefers-reduced-motion: reduce)" srcset="docs/assets/field-lab.png">
  <img src="docs/assets/field-lab.webp" width="100%" alt="The aircraft traces a route over the GSI survey. Lighter blue indicates a stronger field. At the last reading the view moves inside the magnetometer to show precession, then the map search begins.">
</picture></a></div>

[Play in your browser](https://mehulbandhu.github.io/rotorfield/docs/field-lab/) · [Download](docs/field-lab/RotorField-Lab.zip?raw=1) · [How the simulation works](docs/field-lab/README.md)

We then hide the starting point. The matcher gets the shape and direction of the path and the readings you just saw. Can it put the path back in the right place?

This is an easier test than a real flight. We use the same map to generate and match the readings, and we know the path exactly. In flight we’d have to estimate it.

### 7. Other sensors we’re considering

An Overhauser magnetometer could give us a stronger proton signal by transferring polarisation from electron spins. We’d like to build one and measure how much signal we gain for the power we put in.

A helium-4 instrument is a longer-term project. It uses a discharge to excite helium atoms and laser light to read a magnetic resonance. The first step would be to hold that resonance steady on the bench.

[Sensor designs and trade-offs](docs/ppm-notes.md#the-next-instruments)

## Simulations

One habit I picked up studying physics at the University of Edinburgh was to run the experiment on a computer before building the kit. Before we started shrinking the PPM, I wanted to know whether a reading every few seconds would be fast enough.

We [replayed six F450 flights](docs/field-notes.md#what-we-know-about-drift-on-our-drone), using GPS for the first five seconds of each window. We then let the IMU estimate our position and kept GPS for comparison. The median difference grew from 2.8 m after ten seconds to 42 m after thirty and 254 m after a minute. The windows overlap, and fewer flights cover the longer intervals.

### The GSI map

For the longer routes we used the GSI Block 8 magnetic survey. The survey aircraft flew roughly 80 m above ground, with most lines about 300 m apart. We haven’t checked how well that map describes the field down at the heights we flew the F450.

<details>
<summary>How much detail did the survey capture?</summary>

![The survey aircraft’s tracks across Block 8 and an eight-kilometre detail.](docs/assets/inline/gsi-survey-tracks.webp)

The lines running across the main tracks are about 3 km apart. We left them out, rebuilt the map from the main tracks and checked our predictions against 233,029 readings along 156 crossing lines. The median absolute difference was 3.1 nT. The 95th percentile was 26.9 nT.

The published grid has a value every 37.5 m. Much of that detail comes from interpolation. The simulated readings and the map used for navigation share the same survey.

[See the field along a 10 km route](docs/field-notes.md#a-10-km-profile) · [Map checks](docs/evidence/paired-map.csv) · [How we modelled survey errors](docs/paired-simulations.md#what-is-measured-and-what-is-assumed)

</details>

### Does measurement rate affect navigation?

At 15 m/s we’d fly 69 m in the 4.6 seconds we allowed for a PPM-Lite reading. At 1 Hz we’d cover 15 m between readings. At 5 Hz we’d cover 3 m.

We simulated 100 routes of 10 km each, five times at each of five speeds. To isolate timing, we took the same simulated 5 Hz recording and skipped readings. We kept the noise at 25 nT per reading.

<img src="docs/assets/inline/ppm-speed.webp" width="100%" alt="Median horizontal error after 10 km at five speeds, using a flight plan or visual-inertial odometry with magnetic readings every 4.6 seconds, every second or five times a second.">

At 15 m/s, most of the gain came with the jump to one reading a second. With a plan and a clock, median error fell from 101 m to 85 m, then to 79 m at 5 Hz. With VIO, the same three results were 54 m, 41 m and 42 m.

<details>
<summary>What happens if faster readings are noisier?</summary>

We gave each design its own measurement window, delay and noise level. With the plan and clock alone, the median error after 10 km was 186 m. Adding PPM-Lite brought it down to 76 m. The proposed 1 Hz and 5 Hz designs came in at 78 m and 79 m. At this speed there was little to choose between them.

<img src="docs/assets/inline/ppm-rate.webp" width="100%" alt="Median and 95th percentile position errors at different sensor noise levels with a plan and a clock.">

We also tried the IMU and magnetic readings alone. In the timing test, the median errors after a minute were 192 m, 182 m and 172 m. When we switched off tilt drift in the model, they fell to 102 m, 98 m and 102 m. That tells us how much the simulated tilt mattered. We couldn’t isolate the gyro’s contribution from this test.

[Timing results](docs/evidence/ppm-speed.csv) · [Sensor models and short-flight checks](docs/paired-simulations.md)

</details>

### How much drift can we correct?

We compared VIO with and without magnetic readings on the same 500 simulated flights. Each covered 20 km in about 22 minutes at 15 m/s.

We modelled a higher-grade IMU and simulated the motion a camera would see. For the TEMPOL toroid we used our best simulated receiver result, 1.18 nT RMS at 1 Hz under clean conditions. We still need to measure that on the bench. For the flight replays we added survey errors, interference and missed readings.

<div><a href="docs/assets/ppm-20km.mp4"><picture>
  <source media="(prefers-reduced-motion: reduce)" srcset="docs/assets/ppm-20km.png">
  <img src="docs/assets/ppm-20km.webp" width="100%" alt="One 20 km GSI flight with visual-inertial and magnetically aided position estimates. Below it, median and 95th percentile errors across all 500 simulated flights.">
</picture></a></div>

Over the second 10 km, median error grew from 70.5 m to 149.1 m with VIO alone. With magnetic updates it went from 39.6 m to 40.7 m.

The map shows one flight. The graphs cover all 500. Magnetic updates helped on 438 flights and made the estimate worse on 62. Even as the median levelled off, the 95th percentile grew from 138 m to 195 m.

[Full replay](docs/assets/ppm-20km.mp4) · [All six methods and their assumptions](docs/ppm-20km.md) · [Results by flight](docs/evidence/ppm-20km-flights.csv)

### How far along the flight plan are we?

In our first camera-free test we used a clock to advance along the route. If a headwind delays us, we could be looking for a magnetic pattern on the far side of a bend we haven’t reached yet.

This time we used the IMU to estimate our movement every fifth of a second. When a magnetic reading came in, we checked it against the map near that estimate. We carried the corrected position and speed into the next step. The estimator never saw the true distance flown.

We tried this on a separate set of 81 routes, each with five sets of disturbances. Every method saw the same 405 simulated flights. The plan gave us an expected course and speed. None of the estimates steered the aircraft.

| What we used | Median error at 20 km | 95th percentile |
| --- | ---: | ---: |
| Plan + IMU | 229 m | 607 m |
| Plan + clock + PPM, with progress corrections | 71 m | 545 m |
| Plan + IMU + PPM | 55 m | 301 m |
| VIO | 151 m | 313 m |
| Plan + VIO | 134 m | 333 m |
| Plan + VIO + PPM | 36 m | 142 m |

Both methods had the flight plan. On 299 of 405 flights, the IMU and PPM gave a closer estimate of the final position than VIO did. But ten of the magnetic estimates were more than 500 m off. None of the VIO estimates missed by that much.

### When can a magnetic fix be wrong?

This flight finished just 32 m from the true position. Near the halfway mark we were 245 m off, and the filter still reported a small uncertainty.

<img src="docs/assets/inline/lock-recovery.webp" width="100%" alt="A simulated flight where the error crosses 200 m near 9 km while the estimated uncertainty stays below it. The position estimate recovers before the end.">

After the first minute we checked for stretches of ten seconds when the estimate was over 200 m off but the filter put its entire 95% uncertainty ellipse inside that radius. We only counted cases where it kept accepting magnetic readings. We could spot these possible false locks in replay because we knew the true path.

With the plan, IMU and PPM, 84 flights triggered that check. Of those, 56 finished within 200 m. We’d have missed them if we’d only checked the final position.

We shifted each route by 200 m in 16 directions to see how much the readings changed. Where the traces looked most alike we saw 44 flags in 135 flights. Where they were easiest to tell apart we saw 13 in 135.

[How we checked for false locks](docs/locking.md) · [All 405 flights](docs/evidence/lock-flights.csv) · [The flight above](docs/evidence/lock-example.csv)

### Finding position after a lost start

So far we’ve known where we took off. What happens if we lose our position altogether?

[![Three simulated flights finding position after a lost start](docs/assets/inline/lost-start-preview.webp)](docs/assets/lost-start.mp4)

These three simulations start with a large position error. As we move, we can rule out paths that no longer fit the readings. A distinctive sequence can give us a fix over a short distance. Where the pattern repeats, we may have to travel much further.

We’d like to try this at sea, or with a search and rescue team in a mapped tunnel. Each would need its own survey. These examples use a map of land.

[Full replay and simulation notes](docs/assets/README.md#finding-position-after-a-lost-start)

## Where do we go next?

The hardest part of correcting drift is knowing when to ignore a magnetic fix. We want to see whether we can spot two equally plausible paths before the estimate jumps to the wrong one.

For the smaller PPM, our first test is to measure repeatability at one reading a second. Then we’ll run the motors and do it again.

In the 405-flight study, quadrupling the simulated aircraft field took us from 84 flagged flights to 287. We’ll try training a neural network to predict the interference left over after the physical Tolles–Lawson correction. We’ll compare it with TL alone on flights kept out of training.

### How much of the map do we need to survey?

In [my earlier map experiments](https://github.com/MehulBandhu/magnetic-navigation/blob/main/docs/problem2.md#c-compare-against-the-floor), I hid 75% of a simulated magnetic map and trained a transformer to fill the gaps. Its mean squared error came within 9% of the theoretical minimum for that model.

I wanted to see how much we could recover from a real survey. Here’s a 10 km square from GSI Block 8. From left to right you can see the part I kept, a Gaussian model’s prediction and the original survey.

<img src="docs/assets/inline/survey-border.webp" width="100%" alt="A GSI survey with a region hidden, a Gaussian reconstruction of that region and the original survey on the same scale.">

In a separate test we hid half the map in 1.6 km squares. The Gaussian model’s error was 75 nT RMS and the U-Net’s was 79 nT. When we doubled the width of the missing squares and kept the same fraction hidden, those errors rose to 99 nT and 104 nT.

How far apart can we fly the survey lines and still navigate? We’ll remove whole lines, fill the gaps and replay independent flights. We’ll measure position error and count wrong fixes as the spacing grows.

[Reconstruction results and limits](docs/field-evidence.md#reconstructing-missing-survey-data) · [Tile results](docs/evidence/reconstruction-tile_table_test.csv)

## More Work in progress

We’re working on a 1.5 m fixed-wing aircraft for longer survey lines. In our [fixed-wing simulation](studies/fixed_wing_survey/README.md), even a small deviation from the planned line could change the field at the sensor by more than the interference left after calibration. We’ll need a precise record of where we flew.

We also want to try this at sea. Can we map a patch of water and then use those readings to locate a vessel on a second pass?

### The timeline we have

We’ll keep GPS running as an independent reference. Each time we change the model, we’ll check it against a flight we haven’t used before.

<picture>
  <source media="(prefers-reduced-motion: reduce)" srcset="docs/timeline/still.webp">
  <img src="docs/timeline/flight.webp" width="100%" alt="A point cloud moves from survey lines to server racks, a longer route, a bounded trial and a fixed-wing aircraft.">
</picture>

| Phase | Test | What we’ll check |
| --- | --- | --- |
| 01 | Record a survey | Fly the same line both ways. Do the readings agree at the same position and height? |
| 02 | Simulated replay | Give the estimator the starting fix, flight plan and sensor readings. Compare its track with GPS afterwards. |
| 03 | Extend the route | Fly longer routes at different heights and over different ground. Do we see as much drift and as many false fixes as we did in simulation? |
| 04 | Fly a bounded area | Use magnetic fixes to correct the course inside a test area. Keep a separate boundary check and a pilot ready to take over. |
| 05 | Navigate by the map | Use magnetic fixes as the main position reference and the IMU between fixes. Score the whole flight against an independent track. |
