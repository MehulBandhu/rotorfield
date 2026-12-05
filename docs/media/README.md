# Animations

## How magnetic matching works

[![Magnetic matching explained over real survey data](how-it-works-preview.gif)](how-it-works.mp4)

[Full video](how-it-works.mp4), 40 seconds, 1920 × 1080 at 30 fps. Supplied as `how_it_works.MP4`, included unchanged. The preview shows the full clip at reduced resolution and frame rate.

The animation moves from satellite imagery to a magnetic-field surface, then follows a simulated aircraft collecting a sequence of readings. Candidate places narrow as more of the pattern is available. Its overlay identifies real survey data and a simulated flight. Surface height shows magnetic field strength, not terrain elevation. The satellite credit is retained in the original clip.

The displayed “places that fit” percentage illustrates search narrowing. It is not a measured flight accuracy or a calibrated probability of a correct fix. This clip explains the idea; it does not establish an operating envelope.

## Finding position after a lost start

[![Three simulated lost-start searches and tracking replays](lost-start-preview.gif)](lost-start.mp4)

[Full video](lost-start.mp4), 30 seconds, 1920 × 1080 at 30 fps. Supplied as `C_lost_start_v2.MP4`, included unchanged. The preview retains the full clip.

Three simulated flights on the GSI Block-8 magnetic map begin with large position errors. The overview and close-up show true position, dead reckoning, the magnetic estimate, and the search probability per 200 m cell. The lower panels show search/tracking events and position error against simulated time. The overlay labels the reference height as 80 m above ground. Playback is compressed relative to the minutes shown on the plot.

These are selected simulation replays, not measured flights or a closed-loop return demonstration. The run IDs, full configuration, and scoring tables were not supplied with these clips. The displayed errors describe the selected replays; they are not a new aggregate performance result or evidence that the proposed aircraft sensor has achieved that accuracy.

Both original files and derived GIF hashes are recorded in the [evidence manifest](../evidence/provenance.json).

## Flight 47 calibration

[![Fitting cost and coefficient stability](tl-calibration-preview.gif)](tl-calibration.mp4)

[4K video](tl-calibration.mp4), 12 seconds at 20 fps. The preview is a reduced-size GIF of the same video. The original poster is also [included](tl-calibration-poster.jpg).

The left panel is a two-dimensional slice through the eight-parameter TL fitting objective. Gold search paths replay gradient descent for illustration; the actual fit used ridge regression. The right panel shows 160 existing conditional bootstrap refits projected onto those directions, with a visual density contour. It is not a Bayesian posterior.

The displayed reductions, 52.8 to 16.2 nT on Flight 44 and 14.5 to 13.0 nT on Flight 45, are within-flight SDs on the same powered samples above 10 m under the 8 Hz convention. These are flights excluded from the fit, not absolute field-reference errors. [Results and method](../clean-site.md).

## Survey-wide run

[![Routes and error distributions over the GSI map](survey-simulation-poster.png)](survey-simulation.mp4)

[Full video](survey-simulation.mp4), supplied as `D_all_flights_survey_final.MP4`. It shows 200 simulated flights over GSI Block-8, labels the reference height as 80 m, and builds endpoint-error histograms for dead reckoning and magnetic navigation. The video is 48 seconds long.

The final displayed medians are 744 m for dead reckoning and 12 m for magnetic navigation. These are values shown in the animation; the underlying run table and configuration were not included with this upload. They are not measured flight results or directly comparable with the later short-flight scenarios. The preview is a frame extracted at 24 seconds, without changing the plot.

## Earlier sensor comparison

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

## Add later animations

For each new selected clip, record whether it is a simulation, a replay of measured data, or physical flight footage. Include the run ID, data source, playback speed, what the overlays represent, and any assumptions that change the interpretation. Use a short GIF preview and link a full MP4 from the same repository when useful.
