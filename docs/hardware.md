# Aircraft and sensor setup

## The PPM

I designed the PCB for a proton precession magnetometer (PPM) and used the PPM for a magnetic survey on the terrace.

![PPM PCB photographed under red lighting](figures/ppm-pcb.jpg)

The board I designed for the PPM. This photograph records the build; a well-lit component view can be added later.

## Terrace measurements

![Terrace PPM survey and numbered path](figures/terrace-ppm-route.png)

The terrace map was measured using the PPM. The numbered figure uses metre axes and shows a path over the mapped field.

![Terrace PPM field relative to 41905 nT](figures/terrace-ppm-relative-field.png)

The second supplied view uses row and station indices, with field plotted relative to 41,905 nT. Its colour scale and coordinate labels differ from the numbered map.

The PPM measurements agreed with the drone magnetometer readings in these tests. The original paired readings, their positions and heights, and a plot of the differences will make that comparison explicit. No numerical agreement threshold is claimed here.

The survey height, timing, grid spacing, interpolation method, and meaning of the map markers should accompany the original survey notes. These local terrace measurements are separate from the GSI regional survey used by the navigation simulations.

## The aircraft

![Multirotor test setup with boom and wiring](figures/drone-setup.jpg)

The short-flight study identifies an F450 platform. The flight-analysis records identify an MMC5983MA magnetic sensor, battery-current telemetry, aircraft attitude and GPS, and range measurements used to estimate height.

The Flight 41–43 record states that the hardware was unchanged from Flights 37–39. It also records confirmed landings during Flight 41. These facts matter when interpreting changes between runs: the analysis should not invent a hardware revision to explain a better-looking signal.

| Item | What is recorded |
| --- | --- |
| Aircraft | F450 platform; detailed build and parts list still to document |
| PPM | PCB designed for the proton precession magnetometer; used for the terrace survey |
| Magnetic sensor | MMC5983MA; native SET/RESET samples form globally disjoint pairs |
| Static calibration | Revised Flight 38 ellipsoid model, transferred without evaluation-flight refitting |
| Supporting measurements | Current, attitude, GPS, and range; availability and timing differ by recording |
| Sensor mounting | Overall setup is photographed; axis markings, exact pose, and lever arm still need labelled close-ups and measurements |
| Proposed toroid | Simulation concept; not built or flown |

The supplied aircraft photograph shows the physical setup but does not establish which flight IDs used it. The exact mounting pose, distances, axis markings, and setup dates still need to be matched to the run notes. The proposed toroid in the sensor simulations remains separate from the photographed PPM PCB.

Sources: [short-flight record](../studies/short_flight_study/README.txt), [later-flight record](../studies/interference_study/flights_0041_0043/README.txt), [static calibration source](../studies/interference_study/calibration_0038/revised_calibration.py).
