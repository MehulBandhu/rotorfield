# The experiment journey

The work has moved between two questions: can the map provide useful position information, and can the aircraft measure that information cleanly enough? The sections below follow those questions. They are a reconstruction from the saved studies, rather than a dated field diary.

## 1. What happens where the map is missing?

The checkerboard experiment hid alternating squares of a magnetic survey and compared predictions with the hidden values. It separated exact training-example replay from evaluation on different geography. The fresh networks showed late overfitting on the fixed training bank.

The next question was whether a filled map actually improved position tracking. The earlier gap-crossover study produced an apparent harm boundary. Its oracle control reproduced much of that harm even with correct map values under the same uncertainty model. That meant the apparent boundary could not be treated as a physical limit on map gaps.

The operational sparse-map study followed with sparse survey observations, separate finer-field truth, paired routes, and explicit uncertainty checks. Reconstruction scores and navigation scores remain separate throughout.

**Decision carried forward:** judge map fills by their effect on the estimator and by uncertainty calibration, alongside field-prediction error.

Sources: [checkerboard method](../studies/checkerboard_study/METHOD.md), [gap-crossover record](../studies/gap_crossover_study/README.txt), [operational study](../studies/operational_gap_study/README.txt).

## 2. How do sensor timing and motion change the result?

The PPM studies compared recording windows, reading cadence, noise, speed, and motion aiding. Only the recording interval averages the field; the rest of a measurement cycle is not interchangeable with recording time. The initial comparison was followed by stress studies with paired motion, dropouts, and acquisition controls.

The proposed faster toroid sensor remained a model. Its assumed noise could outweigh the benefit of extra readings. The stronger paired comparisons did not establish a device winner.

**Decision carried forward:** keep measured sensor performance separate from proposed hardware specifications, and preserve the assumptions behind each comparison.

Sources: [study overview](../studies/ppm_speed_study/README.md), [initial assumptions](../studies/ppm_speed_study/DECISIONS.md), [stress assumptions](../studies/ppm_speed_study/STRESS_DECISIONS.md).

## 3. Building the PPM and measuring the terrace

I designed a PCB for a proton precession magnetometer and used the PPM to map the magnetic field on the terrace. The supplied maps and [board photograph](hardware.md) document this part of the work.

The PPM measurements agreed with the drone magnetometer readings in those tests. The paired observations and their differences will be added with the survey notes. This local comparison is separate from the GSI regional map and from the airborne TL evaluation.

## 4. What did the aircraft actually measure?

The flight-analysis work used real sensor and aircraft recordings. The revised static calibration came from Flight 38 and was transferred without refitting to the later evaluation recordings.

The recorded setup was unchanged for Flights 41–43. Flight 41 included confirmed landings and large near-ground changes. Flight 43 included a longer, higher segment with less variation. Height, position, attitude, and electrical load were not independently controlled, so these observations do not isolate a single cause.

**Decision carried forward:** retain the native readings and use motion and height criteria to select comparison windows. A visually smooth interval alone is not enough to call a flight quiet.

Source: [flight record](../studies/interference_study/flights_0041_0043/README.txt). The [hardware page](hardware.md) lists what is documented and what still needs to be added.

## 5. Could TL compensation improve on the static calibration?

Tolles–Lawson models describe orientation-dependent platform interference. The full model fitted on Flight 37 did not transfer well to the other recordings.

![The full Flight 37 TL fit increases observed scatter on the other flights](figures/tl-transfer-failure.png)

Each pair compares the fixed static calibration with the full Flight 37 TL candidate on the same evaluation samples. The vertical axis is logarithmic. The large increase on Flight 42 is retained in the comparison.

A later extension fitted residual corrections using combinations of source flights. A candidate trained on Flights 41 and 42 reduced observed scatter modestly on Flights 37 and 43, which were excluded from its fit.

![The pooled residual candidate makes modest changes on Flights 37 and 43](figures/tl-pooled-transfer.png)

| Evaluation recording | Static baseline SD | Residual candidate SD | Mean shift from baseline |
| --- | --- | --- | --- |
| Flight 37 | 99.4 nT | 98.1 nT | −61.7 nT |
| Flight 43 | 69.5 nT | 62.2 nT | −31.8 nT |

The mean shift matters: there is no independent field reference to decide whether it is correct. The error bars show conditional calibration-resampling sensitivity, not total accuracy. These recordings had already been explored, so this is retrospective evaluation on flights excluded from fitting, rather than a fresh blind trial.

**Decision carried forward:** keep the static calibration as the working baseline. Treat the pooled residual fit as an exploratory candidate requiring a fresh test.

Sources: [TL study](../studies/interference_study/airborne_tl_study/README.txt), [initial protocol](../studies/interference_study/airborne_tl_study/PROTOCOL.json), [public summary tables](figures/README.md).

## 6. Moving the flights off the terrace

On 3 December, Flights 44–47 moved the tests away from the terrace with the hardware unchanged. Flight 47 supplied an eight-term residual TL correction, while the Flight 38 static baseline remained fixed. The correction was then applied to Flights 44 and 45 without refitting or aligning their means.

On identical powered samples above 10 m with the same processing, observed SD changed from 52.8 to 16.2 nT on Flight 44 and from 14.5 to 13.0 nT on Flight 45. This is a stronger transfer result than the earlier pooled residual, though it still does not independently establish absolute field accuracy.

The [results and animation](clean-site.md) keep the source-only selection, relaxed training gate, processing convention, and site context together. Flights 48–49 returned to the terrace and remain a separate follow-up. The animation's search paths illustrate the fitting objective; they are not original optimizer logs.

**Decision carried forward:** freeze the candidate and evaluate a fresh recording with an independent field reference, rather than choosing another model from the existing evaluation flights.

## 7. What changes when flight variation enters the simulation?

The short-flight study used variation from the recordings to build conditional sensor scenarios. It compared known and unknown launch conditions, magnetic updates and inertial baselines, and outbound/return simulations.

The recorded flights were short and low. Their variation cannot be assumed to describe sustained forward flight, and the survey map was collected at a different height. Reliable 100 m navigation and return was not established by these simulations.

**Decision carried forward:** identify which physical uncertainty blocks the next useful result before adding more simulation complexity.

Source: [short-flight method and assumptions](../studies/short_flight_study/README.txt).

## The next entries

The terrace map, PPM board photograph, and aircraft photograph are now included. The walking tests still need their dates, setup descriptions, and recordings, along with the paired PPM/drone comparison and a flight-by-flight setup log. No wiring changes have been inferred from differences in the plots.

For each new experiment, use this small record:

```text
Date and run ID:
Question:
Setup and calibration used:
What changed since the previous run:
What stayed the same:
Observation, including unsuccessful results:
Interpretation and other possible explanations:
Next decision:
Links to photographs, data, and the analysis version:
```
