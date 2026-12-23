# Aircraft and sensor setup

I built PPM-Lite to measure the field on foot. It was too heavy for our F450, so we flew a smaller three-axis magnetometer. We used both instruments on the terrace, then took them to an open plot.

## The PPM

I designed the PPM-Lite Rev A board. The photographs show the board, the powered circuit under red light and the assembled instrument with its sensor and control box.

<p align="center"><a href="assets/ppm-board.jpg"><img src="assets/ppm-board.jpg" width="44%" alt="PPM-Lite Rev A circuit board"></a> <a href="assets/ppm-pcb.jpg"><img src="assets/ppm-pcb.jpg" width="33%" alt="Wired circuit board with the red LEDs on"></a> <a href="assets/ppm-complete.jpg"><img src="assets/ppm-complete.jpg" width="18.5625%" alt="PPM-Lite sensor and control box"></a></p>

The [instrument notes](ppm-notes.md) explain how we convert the signal frequency to field strength, how we checked repeatability and what we plan to test in the smaller sensor. We’ve printed parts to check the fit of the toroidal design. We’ve yet to measure the reading rate or precision of a complete prototype.

## Terrace measurements

![Terrace PPM survey with a numbered path over the measured field](assets/terrace-ppm-route.png)

The map shows the terrace survey in metres and nanotesla. The [terrace log](evidence/terrace-grid.csv) contains 56 readings, of which 33 passed the instrument’s quality check. We reconstructed the grid from the order of the readings. The [export script](../studies/investor_visuals/story_data.py) assigns seven consecutive readings to each of eight columns.

We don’t have paired readings from the drone and the PPM at matching positions and heights on the terrace. The [drone height test](field-evidence.md#terrace-height) shows how the field and the spread of the readings changed as the aircraft climbed.

The [50-point survey on foot](ppm-notes.md#outdoor-survey) was a separate experiment on an open plot. The nearest drone sample was about 22 m from our estimated plot position, at a height of 16.2 m. Its mean was 94.9 nT above the average for the plot. The [comparison](vector-sensor.md#comparing-with-ppm-lite) includes differences in time, place and height.

## The aircraft

<img src="assets/drone-setup.jpg" alt="F450 test setup with the sensor boom and wiring" width="480">

We mounted an MMC5983MA at the end of a 60 cm carbon-fibre boom using [3D-printed mounts](assets/f450-boom.jpg). Each three-axis vector comes from one SET measurement and one RESET measurement. We used each conversion once. The [sensor notes](vector-sensor.md) include the raw counts, conversion and calibration.

The flight logs include battery current, attitude, GPS and range measurements. When we report lidar height, we mean the vertical clearance above the surface below the aircraft. On the terrace, that surface was the roof. The later [out-and-back recording](evidence/rf-transect.csv) uses barometric height relative to takeoff.

| Recording | Where and what we measured |
| --- | --- |
| 37–39 | Terrace trials. For 38 we removed the propellers and rotated the aircraft with the sensor about 2 m above the terrace. |
| 41–43 | Further terrace flights with the same hardware. Flight 41 included landings, so we separated airborne and ground readings. |
| 44–47 | Four sites away from the terrace. We fitted the in-flight correction on 47 and tested it on earlier recordings 44 and 45. Only a moving sample was available at the highest point of 46. |
| 48–49 | Back on the terrace. Neither flight met the original quiet-hover criteria. |

The photographs document the installation. We haven’t matched individual photographs to flight IDs or measured the precise sensor orientation and offset for every recording.

[Flight log notes](../studies/interference_study/flights_0041_0043/README.txt) · [Site and height references](evidence/flight-site-context.json) · [Off-terrace results](clean-site.md) · [Project overview](../README.md)
