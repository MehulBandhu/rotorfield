# Magnetic matching with a flight plan

The method estimates progress and sideways displacement from an ordered stream of scalar magnetic readings, a launch GPS fix, and a rough flight plan. It can run on a recorded track without feeding a reconstructed INS trajectory into the matcher. The reference case is the F450 study on the 10 km² Geological Survey of India (GSI) tile. The field replay and the abstract closed-loop demonstration answer different questions.

## GSI tile replay

- Simulate a GPS-guided reference flight. Give the matcher the launch fix, planned route, time, and magnetic readings as they become available. Keep later GPS positions out of the replay estimator and use the reference positions for scoring.
- Treat the plan as an expectation about motion. The matcher maintains weighted hypotheses for progress, pace, and sideways displacement. It compares each candidate's predicted field against the incoming reading while estimating nuisance offsets. In particular, a repeated or locally flat pattern can leave position ambiguous.
- Compare the plan alone, plan plus magnetic readings, the existing INS plus magnetics, and a shuffled magnetic control. Every method is scored on the same underlying paths. The shuffled control preserves the first 20 readings and permutes the rest within the flight.
- Use only observations available at the scored second. The replay reports the median of per-flight en-route medians, the fraction of scored estimates within 50 m, and how often a claimed 95% fix misses that bound. En-route scoring excludes the first minute and the last 10% of each flight. The final GPS-guided position estimate can be scored separately.

### F450 inputs used in this replay

| Term | Value and interpretation |
|---|---|
| Reading scatter | Independent Gaussian noise, 21 nT standard deviation per reading at 1 Hz. Anchored to native scatter in flights 44–49, with post-calibration 1 Hz accuracy remaining unverified. |
| Map discrepancy | One spatially correlated pattern per trial, 20 nT RMS with 127 m correlation length. Nearby positions share error. |
| Heading-dependent residual | Two sinusoidal coefficients with 25 nT standard deviation each. At any fixed heading the combined residual has 25 nT standard deviation across trials. |
| Sensor-to-map offset | An unknown initial offset with 500 nT standard deviation. |
| Slow offset drift | Random walk with 0.2 nT/√s diffusion scale. |

The 240 replays cover 500 m and 1,000 m radii with steady pace, changes in pace, and lateral deviations. Each condition has 40 paired flights. In the off-course case, plan plus magnetics reduced the median en-route error from 60 to 33 m at 500 m radius, and from 51 to 45 m at 1,000 m radius. Off-course fixes claiming 95% confidence within 50 m still missed that bound 13–15% of the time. The observations come from the same GSI grid used by the matcher, with modeled discrepancies added. These results measure offline position estimation using a synthetic GPS-guided reference. Field accuracy and autonomous return performance remain unverified.

[Results by scenario](evidence/gsi-plan-comparison.csv) · [Paired flight errors](evidence/gsi-plan-pairs.csv)

The full replay report (`README.md`), site map (`gsi_site_replay.png`) and original table (`comparison.csv`) are stored locally under `survey_reference/explorer/demo/f450_return_study/plan_matching_results/`.

## Abstract closed-loop demonstration

The separate synthetic-map experiment lets estimates steer a simplified vehicle. It scores where that vehicle actually stops and requires that it physically complete the loop. The synthetic field noise is 0.23 in arbitrary field units. The exercise illustrates that a distinctive field can improve returns, and that a mismatch can increase the median and tail of the stopping error once a wrong estimate affects steering. The fallback using GPS standby and return-to-launch was excluded. Keep these results in abstract units.

[Closed-loop method and results](../synthetic_closed_loop/README.md). The local plots are `synthetic_closed_loop/paths.png` and `synthetic_closed_loop/return_errors.png`.
