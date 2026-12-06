# Visuals

Photos, plots, and animations used in the project overview. Sources and hashes are in the [evidence manifest](../evidence/provenance.json).

## Animations

### How magnetic matching works

[![Magnetic matching explained over real survey data](how-it-works-preview.gif)](how-it-works.mp4)

[Full video](how-it-works.mp4), 40 seconds, 1920 × 1080 at 30 fps. Supplied as `how_it_works.MP4`, included unchanged. The preview shows the full clip at reduced resolution and frame rate.

The animation moves from satellite imagery to a magnetic-field surface, then follows a simulated aircraft collecting a sequence of readings. Candidate places narrow as more of the pattern is available. Its overlay identifies real survey data and a simulated flight. Surface height shows magnetic field strength, not terrain elevation. The satellite credit is retained in the original clip.

The displayed “places that fit” percentage illustrates search narrowing. It is not a measured flight accuracy or a calibrated probability of a correct fix. This clip explains the idea; it does not establish an operating envelope.

### Finding position after a lost start

[![Three simulated lost-start searches and tracking replays](lost-start-preview.gif)](lost-start.mp4)

[Full video](lost-start.mp4), 30 seconds, 1920 × 1080 at 30 fps. Supplied as `C_lost_start_v2.MP4`, included unchanged. The preview retains the full clip.

Three simulated flights on the GSI Block-8 magnetic map begin with large position errors. The overview and close-up show true position, dead reckoning, the magnetic estimate, and the search probability per 200 m cell. The lower panels show search/tracking events and position error against simulated time. The overlay labels the reference height as 80 m above ground. Playback is compressed relative to the minutes shown on the plot.

These are selected simulation replays, not measured flights or a closed-loop return demonstration. The run IDs, full configuration, and scoring tables were not supplied with these clips. The displayed errors describe the selected replays; they are not a new aggregate performance result or evidence that the proposed aircraft sensor has achieved that accuracy.

Both original files and derived GIF hashes are recorded in the [evidence manifest](../evidence/provenance.json).

### Flight 47 calibration

[![Fitting cost and coefficient stability](tl-calibration-preview.gif)](tl-calibration.mp4)

[4K video](tl-calibration.mp4), 12 seconds at 20 fps. The preview is a reduced-size GIF of the same video. The original poster is also [included](tl-calibration-poster.jpg).

The left panel is a two-dimensional slice through the eight-parameter TL fitting objective. Gold search paths replay gradient descent for illustration; the actual fit used ridge regression. The right panel shows 160 existing conditional bootstrap refits projected onto those directions, with a visual density contour. It is not a Bayesian posterior.

The displayed reductions, 52.8 to 16.2 nT on Flight 44 and 14.5 to 13.0 nT on Flight 45, are within-flight SDs on the same powered samples above 10 m under the 8 Hz convention. These are flights excluded from the fit, not absolute field-reference errors. [Results and method](../clean-site.md).

### Survey-wide run

[![Routes and error distributions over the GSI map](survey-simulation-poster.png)](survey-simulation.mp4)

[Full video](survey-simulation.mp4), supplied as `D_all_flights_survey_final.MP4`. It shows 200 simulated flights over GSI Block-8, labels the reference height as 80 m, and builds endpoint-error histograms for dead reckoning and magnetic navigation. The video is 48 seconds long.

The final displayed medians are 744 m for dead reckoning and 12 m for magnetic navigation. These are values shown in the animation; the underlying run table and configuration were not included with this upload. They are not measured flight results or directly comparable with the later short-flight scenarios. The preview is a frame extracted at 24 seconds, without changing the plot.

### Earlier sensor comparison

The [GIF preview](navigation-preview.gif) and [full MP4](navigation.mp4) are unchanged copies of the existing PPM visual-audit animation. This is a simulation replay over a GSI-derived magnetic map, not drone flight footage.

| Property | Existing record |
| --- | --- |
| Run | First preselected trial, `trial=0`, aiding `set2` |
| Motion | 10 km at 25 m/s; 400 simulated seconds |
| Cases | PPM-Lite and proposed 1 Hz toroid |
| Posterior | Original 50 m acquisition grids, snapshots every 10 s |
| Playback | 32 s full video; path moves between snapshots, probability weights are held |
| Endpoint | About 296.94 m position error |
| Platform interference | Excluded |

The graphic's “model confidence” reports posterior mass near its estimated position. It is not an independently calibrated probability of a correct fix. Coarse-grid confidence and motion assumptions are limitations of this earlier run. The proposed toroid remains unbuilt.

The two cases share an endpoint estimate in this replay. That does not demonstrate equivalent physical sensor performance. Use the multi-run comparisons and controls when discussing sensor choices.

Sources: `ppm_speed_study/visual_audit/presentation/magnetic_navigation_preview.gif` and `magnetic_navigation.mp4`, generated by [presentation_animation.py](../../studies/ppm_speed_study/presentation_animation.py). Relative paths and hashes are in the [evidence manifest](../evidence/provenance.json). The original animation metadata remains in the local source directory.

### Add later animations

For each new selected clip, record whether it is a simulation, a replay of measured data, or physical flight footage. Include the run ID, data source, playback speed, what the overlays represent, and any assumptions that change the interpretation. Use a short GIF preview and link a full MP4 from the same repository when useful.

## Figures and tables

These figures show measured data and simulations. Most are unchanged copies of existing plots; the site map and four altitude comparisons are rebuilt from the published measurement tables. Source paths, processing, and hashes are recorded in [the manifest](../evidence/provenance.json).

### Latest off-terrace flights

[flight44-47-site-map.png](flight44-47-site-map.png) covers a north-up 2 × 2 km square, with one GPS marker per site. Red is higher and blue is lower field on a shared absolute nT scale. Inverse-distance weighting fills the square from four high-altitude means; outside their dashed outline it is extrapolation. Flight 46 uses its highest screened candidate, marked with a diamond because it failed the speed gate; the other three use the highest passing windows. Heights differ, GPS is metre-class, and four points do not establish a regional ground-field survey.

[flight44-47-high-altitude.png](flight44-47-high-altitude.png) shows four flight groups, each with raw and static-plus-TL native traces and matching ten-bin distributions. All 334 selected native sample pairs remain, with no smoothing or mean alignment. Each row has its own absolute nT axis. Flight 46 shows its highest candidate as a failed-screen diagnostic; the other three show the highest window passing the existing relaxed telemetry screen. The raw-to-blue change includes both calibration steps, not TL alone.

Both figures are generated by [build_gps_maps.py](../../studies/investor_visuals/build_gps_maps.py) from the [site summaries](../evidence/flight44-47-sites.csv), [selected native samples](../evidence/flight44-47-high-altitude-samples.csv), and [method record](../evidence/flight44-47-gps-method.json).

[flight45-field-height.png](flight45-field-height.png) copies `studies/interference_study/flights_0044_0047/height_averages/flight_45_field_height.png`. It applies the frozen residual to native sample pairs, then forms scalar means. Error bars are within-bin sample SD, not mean uncertainty. This processing differs from the vector-filtered transfer comparison in the results table.

The [latest results](../clean-site.md) link the tables, source-only model selection, exploratory height gate, and site clarification. The [animation notes](README.md) distinguish the fitting-cost replay from the actual ridge fit and bootstrap refits.

### Hardware photographs and terrace maps

The following supplied files are included unchanged. The original filenames and hashes are recorded under `attachments` in the manifest.

| Selected file | Original attachment | Description |
| --- | --- | --- |
| [drone-setup.jpg](drone-setup.jpg) | IMG_4886.jpeg | Multirotor setup with boom and wiring visible |
| [ppm-pcb.jpg](ppm-pcb.jpg) | IMG_4676.jpeg | PCB designed for the PPM, under red lighting |
| [ppm-board.jpg](ppm-board.jpg) | 311B7686-EF8D-4CD0-95B8-EDD1469B8610.JPG | PPM-Lite Rev A board designed for the instrument |
| [ppm-complete.jpg](ppm-complete.jpg) | IMG_4517.jpeg | Complete PPM with sensor assembly and control box |
| [terrace-ppm-route.png](terrace-ppm-route.png) | IMG_4712.PNG | PPM terrace map with numbered path and metre axes |
| [same-ground-three-ways.png](same-ground-three-ways.png) | 03_same_ground_three_ways.PNG | Satellite, terrain, and magnetic-map presentation; satellite credit retained |
| [flight37-selected-intervals.png](flight37-selected-intervals.png) | IMG_4873.PNG | Selected Flight 37 samples and empirical distributions |

The author identifies the red-lit board as their PPM PCB design, the terrace map as PPM measurements, and reports agreement with the drone magnetometer. Quantitative paired comparisons are not supplied here. The [hardware record](../hardware.md) keeps the terrace survey separate from the regional GSI data and aircraft recordings.

The triptych is a supplied presentation image. Terrain and magnetic-layer source details, extent, and rendering should be recorded with the original export; the image alone does not verify alignment or resolution.

### GSI survey tracks

Source: `survey_reference/actual_gsi_tracks.png`; selected copy: [gsi-survey-tracks.png](gsi-survey-tracks.png).

The figure shows sampled GSI survey aircraft measurement positions over the full survey and an 8 × 8 km detail. The lines are original survey coverage, not simulated routes or drone recordings. The saved source notes describe 300 m main-line spacing and 3 km tie-line spacing. Attribution is to the Geological Survey of India; the figure is a project rendering of the supplied data.

The [short-flight protocol](../../studies/short_flight_study/PROTOCOL.json) records the native 37.5 m gradient-enhanced grid, 100 m working reprojection, and nominal 80 m survey height. The [checkerboard method](../../studies/checkerboard_study/METHOD.md) uses a separate 200 m working grid. Grid spacing, survey spacing, and validated physical resolution are different quantities.

### Map-fill comparison

Source: `operational_gap_study/figures/map_versions.png`; selected copy: [map-fill-comparison.png](map-fill-comparison.png). Generated by [analyze.py](../../studies/operational_gap_study/analyze.py).

The six panels show preselected route 0 over the full reference, observations retained at 3.2 km line spacing, linear fill, Gaussian fill, neural fill, and assigned neural-fill uncertainty. The 3.2 km sparse spacing is an experimental mask, not the native GSI line spacing. Black is the true simulated route and yellow is the neural-map position estimate. This is a simulation comparison; the ground-truth path is used for evaluation.

### Checkerboard training

Source: `checkerboard_study/figures/learning_curves.png`; selected copy: [checkerboard-training.png](checkerboard-training.png). Generated by [analyze.py](../../studies/checkerboard_study/analyze.py).

Both seeds use the same finite training bank and geographic split. Loss is normalized hidden-pixel mean squared error. The dotted line marks the checkpoint selected by validation; the continued training-loss reduction and worsening validation loss show late overfitting within this experiment. This plot does not compare the historical budgets of every earlier network.

### Static calibration transfer

Source: `interference_study/calibration_0038/results/revised_calibration/revised_flight_totals.png`; selected copy: [static-calibration-transfer.png](static-calibration-transfer.png). Generated by [revised_calibration.py](../../studies/interference_study/calibration_0038/revised_calibration.py).

Flight 38 supplies the fixed parameters; Flights 37 and 39 are evaluation recordings. The panels use native disjoint sample pairs without additional smoothing. Units differ between panels and are labelled. The highlighted Flight 39 plateau is descriptive, not motion-qualified quiet. [Parameters and validation](../calibration.md).

### Animation

The [media notes](README.md) describe the existing simulation preview and full video, including run selection, playback, confidence semantics, and endpoint error. Animation is kept separate from measured flight footage.

### Flight 43 measurements

![Flight 43 native readings and half-second means](flight43-measurements.png)

Source: `investor_visuals/2026_12_01/02_higher_flight_signal.png`, generated by [build_latest.py](../../studies/investor_visuals/build_latest.py).

The longest continuous Flight 43 interval above 4 m, approximately 60–82 s, was selected without examining magnetic variation. The plot shows native static-calibrated measurements and non-overlapping 0.5 s means, without detrending. It is not a strict quiet-flight interval. The displayed standard deviations describe temporally correlated observations, not isolated instrument noise or mean uncertainty.

The [half-second table](../evidence/flight43-half-second-means.csv) contains the plotted averages and per-bin summaries. Full native samples remain local.

### Full TL transfer

![Full Flight 37 TL model compared on other flights](tl-transfer-failure.png)

Source: `interference_study/airborne_tl_study/figures/flight37_full_tl_transfer.png`, generated by [publish.py](../../studies/interference_study/airborne_tl_study/publish.py).

The fixed Flight 38 static baseline and full Flight 37 TL candidate are evaluated on identical samples in each comparison flight. The logarithmic vertical axis shows observed field standard deviation, not error against an independent reference. The [cross-flight table](../evidence/tl-cross-flight-metrics.csv) contains every original model and phase row; the plotted rows have `train_flight=37`, `model=raw_TL_full`, `phase=high_airborne`, and `is_heldout=True`.

### Pooled residual transfer

![Residual TL and current candidate trained on Flights 41 and 42](tl-pooled-transfer.png)

Source: `interference_study/airborne_tl_study/figures/pooled_candidate_transfer.png`, generated by [publish.py](../../studies/interference_study/airborne_tl_study/publish.py).

The model trained on Flights 41 and 42 is evaluated on Flights 37 and 43. Bars show conditional sensitivity from 80 resamples of 6 s calibration blocks with the model, regularization, and static calibration held fixed. They exclude independent-reference and total model uncertainty. These flights had already been explored.

The [pooled metrics](../evidence/tl-pooled-cross-flight-metrics.csv), [training comparisons](../evidence/tl-pooled-training-cv.csv), and [resampling summary](../evidence/tl-pooled-bootstrap-transfer.csv) retain all original rows, including candidates that performed worse.

### Processing differences

The TL comparison uses 40 Hz interpolation, an 8 Hz low-pass filter, and 20 Hz evaluation; fitting uses the 0.1–0.9 Hz band. Its standard deviations are not interchangeable with native-rate values in the Flight 43 plot. Averaging, filtering, and calibration are different operations and are labelled separately.
