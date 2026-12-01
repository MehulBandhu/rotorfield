# Aircraft and sensor setup

The short-flight study identifies an F450 platform. The flight-analysis records identify an MMC5983MA magnetic sensor, battery-current telemetry, aircraft attitude and GPS, and range measurements used to estimate height.

The Flight 41–43 record states that the hardware was unchanged from Flights 37–39. It also records confirmed landings during Flight 41. These facts matter when interpreting changes between runs: the analysis should not invent a hardware revision to explain a better-looking signal.

| Item | What is recorded |
| --- | --- |
| Aircraft | F450 platform; detailed build and parts list still to document |
| Magnetic sensor | MMC5983MA; native SET/RESET samples form globally disjoint pairs |
| Static calibration | Revised Flight 38 ellipsoid model, transferred without evaluation-flight refitting |
| Supporting measurements | Current, attitude, GPS, and range; availability and timing differ by recording |
| Sensor mounting | Exact pose, axis markings, cable route, and lever arm still need photographs and measurements |
| Proposed toroid | Simulation concept; not built or flown |

## Photographs to add

Use photographs of the actual build. Start with one full-aircraft view and one close-up of the sensor mounting and cable route. Add a readable sensor-axis view and a photograph of the test setting when available.

Caption each photograph with the date, setup version, and the runs that used it. If a mounting distance or orientation is unknown, leave it unknown until measured. Keep original photographs locally; put publication copies in `docs/figures/` after checking location metadata and anything identifying in the background.

No hardware photographs are included yet. The flight plot on the front page comes from the measured recordings.

Sources: [short-flight record](../studies/short_flight_study/README.txt), [later-flight record](../studies/interference_study/flights_0041_0043/README.txt), [static calibration source](../studies/interference_study/calibration_0038/revised_calibration.py).
