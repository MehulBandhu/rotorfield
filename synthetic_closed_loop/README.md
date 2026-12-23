# Closed-loop magnetic fingerprint demonstration

This experiment tests the idea that an ordered stream of scalar readings can correct progress along a planned loop and help a simulated vehicle return home. It uses an abstract two-dimensional vehicle and synthetic magnetic fields. Positions and sensor values use arbitrary units. The study measures a mechanism that could explain the earlier replay results. Field performance on the F450 and GSI site remains unmeasured.

## Result

| Reference field | Controller input | Successful returns out of 160 | Timeouts | Median physical miss | 90th percentile miss |
|---|---|---:|---:|---:|---:|
| Any | Plan only | 5 | 0 | 6.80 | 12.45 |
| Distinct field | Plan plus magnetic readings | 160 | 0 | 0.35 | 0.68 |
| Repeated patterns | Plan plus magnetic readings | 75 | 0 | 1.55 | 3.26 |
| Map mismatch | Plan plus magnetic readings | 54 | 22 | 11.29 | 21.67 |

A successful return requires the vehicle to declare the loop complete, physically cover at least 0.975 turns, and stop within 1.5 units of launch. The median and 90th percentile use all 160 physical endpoints, including where timed-out runs were at the limit. Each cell reuses the same disturbance draws. With the mismatched map, the readings produced more successful returns than the schedule alone and made the median and upper tail worse. That combination matters when evaluating reliability.

## Setup

- The vehicle begins at a known launch point on a circle of radius 10. Each trial has a fixed unknown pace offset, a fixed lateral disturbance, and step-to-step motion noise. Simulated sensor values come from the vehicle's actual position, with an unknown instrument offset and additive noise. Only the simulator and scoring code see the actual position after launch.
- The plan alone predicts progress by elapsed time. The matching arm updates weights on candidate progress and sideways displacement after each reading, then uses its estimated displacement to steer. Each method stops when its own estimate reaches one turn. GPS standby and return-to-launch are outside the experiment, as requested.
- The distinctive map varies along and across the planned path. The repetitive map primarily measures progress and provides very little information about sideways position. In the mismatch case, the vehicle encounters a smooth spatial field component absent from the reference map. The controller and scoring rule are shared across cases.

## Reproduce

Using Python with NumPy and Matplotlib, run `python simulate.py` and then `python visualize.py` from this directory. The visualization script recomputes distances, success counts, timeouts and summary statistics from saved traces. It also checks that the schedule-only control followed exactly the same physical paths in every map condition.

The local outputs are the simulated paths (`paths.png`), the distribution of return errors (`return_errors.png`) and the results table (`comparison.csv`).
