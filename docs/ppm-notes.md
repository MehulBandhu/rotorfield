# PPM-Lite measurements and next designs

[Back to Work so far](../README.md#work-so-far) · [Instrument photographs](hardware.md) · [Sensor study](../studies/ppm_speed_study/DECISIONS.md)

## The animation

We used the first accepted reading in the outdoor survey log. The instrument reported 1,783.42303 Hz, 41,887.612 nT and a decay time of 707 ms. The log contains fitted values. We reconstructed the signal from them because the raw coil voltage was not saved.

For a given sample, precession frequency is proportional to field magnitude. The log uses approximately 0.042576384 Hz per nT. For comparison, the [NIST value for a shielded proton in a spherical water sample](https://physics.nist.gov/cgi-bin/cuu/Value?gammappbar) is 42.57638543 MHz/T. Sample chemistry, geometry and the timebase matter for absolute field measurements.

### Spin directions

We look down the field axis, with Earth’s field pointing out of the page (⊙). Each thin arrow represents the transverse magnetisation of a group of proton spins. Their directions initially coincide, then fan out as the groups precess at slightly different rates. The teal arrow gives the mean transverse magnetisation of the model.

### Coil voltage

The pickup coil responds to the rate of change of magnetic flux. For a damped sinusoid this changes the scale and phase while preserving its frequency and decay time. We normalise the amplitude and choose the phase so the red guide lines up with the vertical component of the teal arrow. The original phase, voltage scale and noise cannot be recovered from the fitted frequency and decay time alone.

```text
f = 1,783.42303 Hz        T = 1/f = 560.72 µs
τ = 0.707 s               A(t) / A₀ = exp(−t / τ)
V(t) / V₀ = exp(−t / τ) cos(2π f t)
```

### Reading the two clocks

The upper plot shows three full cycles in 1.682 ms. Its horizontal axis (Δt) starts at zero for each close-up. We slow each cycle to 1.1 seconds of playback. The dashed trace retains the first three cycles for comparison.

The red dot on the lower curve marks elapsed time (t) since the start of the decay. The four close-ups begin at approximately 0, 353, 707 and 998 ms. Between them we skip whole cycles, so the arrow holds its direction while its length changes. At 707 ms the amplitude has fallen to 1/e, or 36.8% of its initial value.

### Model assumptions

A Lorentzian distribution of angular frequencies with half-width at half-maximum 1/τ gives the exponential decay above. The 27 thin arrows sample equally spaced quantiles of that distribution. We compute the teal arrow and voltage from the exact continuous average. The log alone cannot tell us how much of the decay came from intrinsic relaxation and how much came from variations in the field across the liquid.

[Animation code](../studies/investor_visuals/ppm_precession.py) · [Full video](assets/ppm-precession.mp4) · [Still frame](assets/ppm-precession.png) · [Indian Institute of Geomagnetism on proton precession](https://iigm.res.in/facilities-service-corners/proton-precession-magnetometer)

## Repeatability

The PPM-Lite firmware accepted 79 of 85 readings during the outdoor survey. Most were taken in different places. The spread across that whole survey includes real changes in the field, so we used only the repeat visits identified in the survey layout.

| Pair | First reading (nT) | Second reading (nT) | Absolute difference (nT) |
| --- | ---: | ---: | ---: |
| 1 | 41,887.612 | 41,887.467 | 0.145 |
| 2 | 41,888.728 | 41,888.073 | 0.655 |
| 3 | 41,911.613 | 41,911.736 | 0.123 |
| 4 | 41,909.503 | 41,909.925 | 0.422 |
| First grid station | 41,872.627 | 41,873.247 | 0.620 |

The project’s survey reconstruction identifies the first eight rows as four repeat pairs. Its grid reconstruction averages the next two readings at the first station. The CSV itself has no station IDs, so we rely on that reconstruction. All ten readings passed the firmware check. Using just the four dedicated pairs gives 0.284 nT. Including the grid repeat gives 0.321 nT.

For each pair we subtract the first reading from the second. We divide the mean squared difference by two and take the square root to get the pooled within-pair standard deviation.

```text
dᵢ = secondᵢ − firstᵢ
s = √(Σ dᵢ² / (2 × number of pairs))
```

For this to estimate single-reading noise, the two errors must be independent with the same variance and the local field must be stable. Repositioning and real field changes can increase the estimate. Shared errors can disappear in the subtraction. Five pairs are too few to claim that the instrument outperformed the model.

### What the simulation tested

The archived stationary PPM-Lite simulation generated 256 independent one-second records at a fixed field, with no motion or spatial gradient. It used a 1.2 s decay constant and a 0.5 nT per-reading noise budget. That budget included added frequency jitter. It was set in advance, so this is a test of the assumed noise model and signal estimator.

| Quantity | Simulated | Measured on the ground |
| --- | ---: | ---: |
| Readings used in pairs | 256 | 10 |
| RMS difference within pairs | 0.624 nT | 0.453 nT |
| Pooled within-pair standard deviation | 0.441 nT | 0.321 nT |
| RMS error against known field | 0.475 nT | No reference |

We paired consecutive simulation runs in their original order. Their common true field cancels. The field log’s median reported fit uncertainty of 0.101 nT across the 79 accepted readings is an internal estimate. It cannot quantify absolute error.

[Five measured pairs](evidence/ppm-repeats.csv) · [256 simulation trials](evidence/ppm-simulation.csv) · [Calculation](../studies/investor_visuals/ppm_evidence.py) · [Waveform model](../studies/ppm_speed_study/ppm_waveform.py)

The calculation script reads the original local survey CSV and the saved waveform-study results. The two linked tables contain the values needed to check the published figures without the original site coordinates.

## Outdoor survey

We walked five rows of ten stations with PPM-Lite. The survey layout assigns readings 9 through 59 in the log to this grid, counting the first reading as 1. All 51 passed the instrument check. We averaged the two readings at the first station and used one reading at each of the other 49 stations.

The lowest station value was 41,866.775 nT at row 3, station 1. The highest was 41,920.962 nT at row 2, station 10. The difference was 54.187 nT. These values come directly from the survey points.

### Measured field

Each white dot is a station value. Height and colour show the total field in nT. Blue marks lower values and red marks higher values. The colour scale runs from 41,865 to 41,925 nT, with a pale midpoint at 41,895 nT. We used shape-preserving cubic interpolation along each row and then between rows. The surface ends at the outermost stations. The horizontal axes use station and row numbers, with the relative row offsets of 0, 1, 2, 3.25 and 4.75 from the survey reconstruction. The log does not establish exact distances.

### Trend removed

We fitted a plane by ordinary least squares, giving each station equal weight. With x equal to the station number minus one and y equal to the row offset, the fitted field in nT is approximately 41,881.976 + 4.305x − 0.840y. The second surface uses each measurement minus the full-precision fit. At station 1 in row 3, this gives −13.52 nT. The colour scale for the detrended surface runs from −15 to +15 nT. Grey marks zero, blue indicates values below the plane and red indicates values above it. Removing the plane leaves local variations from all sources, including nearby objects.

### Car and trend removed

The earlier analysis estimated the contribution from a nearby car as well as a broad trend. The archived figure gives the remaining variation relative to 41,905 nT. The lightest areas are above that reference and the darkest are below it. The dot locations, contours and shading are preserved. The original fit parameters and corrected station values were unavailable, so we kept this result in 2D. The car estimate may be imperfect and a nearby fence may also have affected the readings.

[Station readings (CSV)](evidence/ppm-ground-grid.csv) · [3D measured field](assets/ppm-field-3d.png) · [3D detrended field](assets/ppm-detrended-3d.png) · [2D total field](assets/ppm-ground-total.png) · [2D car and trend correction](assets/ppm-ground-residual.png)

[Archived total field](assets/ppm-ground-map.png) · [Archived correction](assets/ppm-ground-residual-source.png) · [Grid calculation](../studies/investor_visuals/ppm_evidence.py) · [3D renderer](../studies/investor_visuals/ppm_relief.js) · [2D renderer](../studies/investor_visuals/ppm_ground_maps.cpp)

## The next instruments

### Smaller PPM

The [two views of the toroidal coil former](assets/rf-former.png) show the same part. Its CAD envelope is 51.2 × 51.2 × 24.4 mm. The winding, liquid, receiver, battery and mounting hardware all count toward flying mass. We still need to weigh a complete prototype.

The [timing study](../studies/ppm_speed_study/study.py) allowed 4.6 seconds per PPM-Lite cycle. The proposed 1 Hz case allocates 450 ms to polarisation and 550 ms to recording. That fills the entire second, leaving no explicit margin for switching, settling or processing. The first hardware question is how many valid estimates we can actually deliver per minute.

The conservative 1 Hz waveform simulation assumed 10 nT noise and returned 10.07 nT RMS error in 256 stationary trials. That case explores the cost of a shorter recording window under deliberately different noise assumptions. We still need to measure the miniature instrument’s precision.

### TEMPOL and copper sulphate

Shorter longitudinal relaxation time (*T*₁) can help the sample build up magnetisation sooner during the polarising pulse. A shorter transverse lifetime (*T*₂) or stronger dephasing also shortens the useful signal (T₂⁎), making the frequency harder to estimate. The best sample must balance both effects.

In the full-size magnetometer we used a 3.0 s polarising pulse with distilled water and a 0.8 s pulse after adding copper sulphate. The 73% reduction applies to the pulse alone. We also shortened the recording window from 1.0 s to 0.7 s.

The [copper sulphate trace](assets/ppm-copper-sulphate.webp) starts when we switched off the polarising current. The spectrum peaks near 1,756 Hz and the fitted decay time is 0.14 s. One trace gives us a field reading. We need repeated measurements to compare precision.

Low-field measurements show that [TEMPOL](https://doi.org/10.1038/s41467-021-24248-9) and [copper sulphate](https://doi.org/10.1038/s42004-023-00965-8) can change both relaxation rates in water. We want to try TEMPOL separately next and compare it with distilled water alone.

### Overhauser magnetometer

Radio-frequency excitation of unpaired electron spins in a suitable radical solution can enhance proton polarisation. The pickup still measures the proton resonance. Adding TEMPOL by itself does not demonstrate Overhauser enhancement.

We would start with matched measurements with the radio-frequency drive off and on. We would compare signal-to-noise ratio, frequency shift, accepted readings per minute and energy per accepted reading. Heating and radio-frequency leakage into the receiver could remove the benefit. We can assess that on the bench before designing an airborne version.

[Overhauser principle, Finnish Meteorological Institute lecture notes](https://helios.fmi.fi/~juusolal/geomagnetism/Lectures/Chapter10_measurement.pdf#page=13)

### Optically pumped helium-4

In the Swarm design, a discharge puts helium-4 atoms into a metastable state. A 1,083 nm laser optically pumps them. The magnetic field splits the atomic energy levels, and tracking the electronic resonance yields field magnitude.

This would require a helium cell, stable discharge, wavelength control, optical detection and resonance tracking. The first milestone is to reproduce a stable resonance against a reference field on the bench. Only then can we judge power, mass, vibration tolerance and magnetic interference for a drone.

[CEA and CNES on the Swarm helium-4 magnetometer](https://cnes.fr/sites/default/files/migration/smsc/swarm/PDF/240609_Publication_ASM_SWARM_Meeting.pdf)
