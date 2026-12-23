"""Build the small, relative GSI Block 8 display raster used in the local field lab.

Run with the local truth80.npz working grid prepared for gsi_sequence.py.
Only the smoothed and colour-quantised window enters the interactive illustration.
Check the original survey's terms before redistributing even a derived display.
"""
import argparse
import base64
from pathlib import Path

import numpy as np
from scipy.ndimage import gaussian_filter


def display_pixels(path):
    # Use the profile animation's 20 km crop, plus a filter halo of 400 m.
    ix, iy = 1599, 1344
    window = np.s_[iy-104:iy+105, ix-104:ix+105]
    with np.load(path, allow_pickle=False) as source:
        if not (np.isclose(source["agl"], 0.08) and np.isclose(source["dx"], 0.1)):
            raise ValueError("Expected an 80 m AGL grid sampled at 100 m")
        if not (np.all(np.diff(source["x"]) > 0) and np.all(np.diff(source["y"]) > 0)):
            raise ValueError("Expected east and north to increase with array index")
        tile = source["map80"][window].astype(np.float64)
        if tile.shape != (209, 209) or not np.isfinite(tile).all() or not source["mask"][window].all():
            raise ValueError("Incomplete coverage of the display area")
    lowpass = gaussian_filter(tile, sigma=1, truncate=4)
    # Display north at the top. Omit the world origin and the absolute level.
    field = lowpass[4:-4:2, 4:-4:2][::-1]
    pixels = np.rint((field - np.median(field)) / 4) + 112
    if pixels.shape != (101, 101) or pixels.max() > 255 or pixels.min() < 0:
        raise ValueError("Unexpected shape or range")
    return pixels.astype(np.uint8)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("working_grid", type=Path)
    parser.add_argument("--out", type=Path, default=Path(__file__).resolve().parents[2] /
                        "docs" / "field-lab" / "survey.js")
    args = parser.parse_args()
    pixels = display_pixels(args.working_grid)
    encoded = base64.b64encode(pixels.tobytes()).decode("ascii")
    body = " +\n    ".join(f"'{encoded[i:i+100]}'" for i in range(0, len(encoded), 100))
    args.out.write_text("""// Derived from Geological Survey of India, Block 8, nominal 80 m AGL.
// Local 20 km display patch, 200 m spacing, 4 nT per level relative to its median.
// Generated with studies/investor_visuals/field_lab_survey.py. North is up.
(() => {
  'use strict';
  const image = atob(
    """ + body + """
  );
  const values = Float32Array.from(image, c => 4 * (c.charCodeAt(0) - 112));
  globalThis.RFMatch = { map: { w: 101, h: 101, dx: 200, values } };
})();
""", encoding="utf-8")


if __name__ == "__main__":
    main()
