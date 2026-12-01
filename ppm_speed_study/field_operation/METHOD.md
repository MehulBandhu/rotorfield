# Field-operation simulation: operating scenario fixed before outcomes

Purpose: test the way navigation would be used, not infer a universal 50 m accuracy from one endpoint distribution.

Operating scenario: fixed-wing waypoint flight, a GNSS-derived starting position (5 m per-axis uncertainty), then no GNSS, no ground-speed truth, no base station. Heading and airspeed are imperfect sensor outputs. Wind is estimated, not supplied as truth after launch. Platform magnetic interference stays excluded under the original scope.

The aircraft steers using its estimated position. Its actual path is generated online and determines its subsequent magnetic observations. No observations or dead-reckoned trajectories are precomputed along the planned path. Outbound and return paths can differ between instruments. Score true goal miss, return miss, cross-track deviation, navigation error throughout the mission, uncertainty coverage, failures and elapsed time separately.

Primary cells: 100 paired missions at each of 15, 25 and 60 m/s, with Lite and toroid 0.5/1/2 Hz, plus dead-reckoning and truth-guided controls. Geometry/site/field/wind draws are shared. Straight-return and new-ground-return plans are balanced. Start A to B is 5 km; return adds about 5-6 km. Timeout and leaving the valid map count as failures, never disappear from the denominator.

Vehicle: 0.1 s control/true-motion steps, coordinated turns, 25-degree bank limit, 20-degree/s roll limit. Guidance uses a speed/radius-dependent lookahead and estimated wind. This is a point-mass aircraft scenario, not validation of a particular airframe or its speed envelope.

Aiding: 2% airspeed scale prior and 0.5 m/s correlated airspeed noise; 2-degree initial heading uncertainty, gyro drift and angular random walk; launch wind estimate uncertain by 2 m/s per axis. True wind has steady 0-8 m/s, 1 m/s slow variation (600 s) and 0.5 m/s gusts (5 s). The navigator estimates airspeed scale, heading bias/drift, wind and barometric offset alongside position. No GPS-derived ground velocity enters after launch. Reference drift is 10 deg/h and 0.35 deg/sqrt(h); 100 deg/h is an explicitly labeled mismatch sensitivity at 25 m/s, not a claim about an unspecified IMU.

Height: 20 m above the nominal survey surface, with 3 m controller variation and a 5 m slowly varying barometer error. Upward-continued map levels are used; no downward continuation. This planar-field height scenario is not a terrain-following/DEM validation. No exact height is passed to the navigator.

Field: native GSI magnetic map plus one fixed two-dimensional unresolved-field realization per mission, survey-line-like error, unknown constant field offset and uncorrected temporal drift. Revisited ground reuses the same spatial error. The filter does not know the truth realization or future path. Reference and stronger map-error cases remain separate.

Instrument: full polarization/record/availability cycles, no free stop or hover. The reference decaying precession estimator generates measurements along the actual recording path. Input signal noise and frequency-error budgets come from the supplied models; current Pico firmware and toroid hardware are unconfirmed. Mount scenario: coil axis nominally vertical; model orientation sensitivity and residual rotation correction separately. No claim that hypothetical ADC noise or bad-reading rates are measured in-flight.

Numerics: main tracking cloud 4,096 particles. Check 2,048/8,192/16,384 on fixed mission IDs before claiming convergence. Preserve all failure tails. Select the example by mission ID, never by outcome. Freeze the main configuration before full evaluation.

Results remain scenario-conditional until the actual aircraft, IMU, mount, firmware and synchronized flight records are available. Ground PPM logs outside this GSI map cannot serve as flight truth here.

The launch wind prior preserves calibration correlation: last-GNSS ground velocity minus measured air velocity forms the wind estimate. Particle wind hypotheses adjust for each particle's airspeed/heading correction, with 1.5 m/s additional launch-estimate uncertainty and 0.2 m/s last-GNSS velocity uncertainty. The slow-wind state is initialized jointly so its initial contribution is not double counted. Approximate wind uncertainty therefore varies with speed; there is no exact wind oracle.

Reference signal validity uses a matched-record coherent SNR threshold of 5 and the fixed tuning window. This replaces a synthetic stationary-percentile coherence cutoff, which was not a measured firmware rule. It is explicitly a reference detection rule, not the deployed Pico decision. All quality tags and rejected readings are exported. The sample is generated at recording end and is applied only at its availability time, including same-tick delivery for the toroid.

Aiding/field random sources are time-only arrays with a common 2400 s horizon, so changing instrument rate or flight duration does not change the wind or aiding-error draws. Temporal error uses the same underlying draws across the reference and stress profiles. Scoring is on common 0.1 s true-motion ticks; export traces are decimated to 1 Hz. Three-node positive quadrature of the phase-response kernel remains strictly inside the recorded interval.

Gyro reference values are scenarios of the order of the ADIS16470 datasheet's 8 deg/h in-run stability and 0.34 deg/sqrt(h) random walk, not a full simulation of that device or a claim about the unspecified actual IMU: https://www.analog.com/media/en/technical-documentation/data-sheets/ADIS16470.pdf . The 100 deg/h case deliberately keeps the filter's 10 deg/h prior and adds stronger field/time errors, outliers and random losses.

The barometric altitude controller holds indicated height: true height is command minus barometer bias plus control error. The navigator receives indicated height, not true height. If true height leaves the 0-40 m-above-survey modeled band, the run is retained with an unsupported-height status; the truth is not clipped or downward-continued. Guidance uses measured/corrected airspeed, not the true plant speed. The G control alone uses true position/heading/current wind and is explicitly an oracle guidance-floor test.

Receiver boundary correction: the specified usable tuning band is applied as an ideal input passband before baseband sampling. This prevents an out-of-band tone aliasing into an apparently valid reading. A targeted alias/in-band recovery test passes. The earlier development outputs are excluded under before_bandlimit_fix/. The identical 100 mission IDs are rerun with this correction; there is no outcome-based replacement. The actual analog frequency response is still a measurement-dependent limitation.
