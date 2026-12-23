# Flight figures and reconstruction

The [project overview](../../../README.md) links to the [methods](../../../docs/field-notes.md) and the selected figures. These scripts also produced an earlier standalone review.

## Rebuild the figures

Use Python with NumPy, pandas, SciPy, Matplotlib, pyproj, Pillow and markdown-it-py, plus img2webp for the animations. Run from the repository root.

```sh
V=studies/investor_visuals/review
python "$V/science.py"
python "$V/surveys.py"
```

These commands use the saved evidence tables. Rebuilding the 10 km profile requires the original prepared survey grid and route bank from the Orca project. It draws the shaded contours directly from the anomaly grid and samples an along-track curve over the first 10 km of route b1.

```sh
python "$V/section.py" "$ORCA_WORKTREE/present/data"
```

## Repeat the analysis

`measurements.py` requires the local interference studies, original paired samples, existing transfer windows and stored calibration objective. It checks the fitted coefficients, the original three-axis magnitudes, and 162 independently exported corrected readings across the two test windows. It exports the GPS track relative to takeoff without adding new geographic coordinates.

`trials.py` requires an Orca research worktree with present/navsim.py, present/route.py, the prepared survey data, the second route bank, and the flights and simstudy Python packages with their processed inputs. The upstream packages create working directories on import. Use a writable study copy. The raw simulator and regional survey files are external dependencies. Plot regeneration and inspection of the full paired results work without them.

```sh
python "$V/measurements.py"
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 python "$V/trials.py" "$ORCA_WORKTREE"
```

Regenerate the figures after updating the data. The simulator draws paired errors for the same 100 prescribed tracks. The driver checks that motion-only errors and true coordinates stay identical across the three magnetic inputs. Its input sensitivity tests keep the original sensor model and add blocks drawn from recorded traces. The [method notes](../../../docs/field-notes.md#simulation-model) explain why these are provisional.

## Earlier review tools

The local scripts in this folder predate the current README. The preview, verification and assembly scripts depend on the archived review draft and its original figure set. The reader stores caption and alt-text approvals in a downloaded review file, tied to the exact media by SHA-256. Changing a caption clears its approval. The review tools do not publish changes.
