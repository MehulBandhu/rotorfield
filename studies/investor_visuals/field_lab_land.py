"""Bake SRTM shaded relief for the live GSI flight. Optional registered Sentinel-2 luminance.

    python field_lab_land.py truth80.npz /path/to/srtm

Land and height use the same north-up 30 km square in the field's local
projection. Input SRTM elevations are metres on a one arc-second grid. The
10 m texture is an interpolation for display. No imagery is extrapolated outside the source footprint.
"""
import argparse
import gzip
from pathlib import Path

import numpy as np
from PIL import Image
from pyproj import Transformer
from scipy.ndimage import gaussian_filter, map_coordinates, zoom


def project(survey, source):
    with np.load(survey, allow_pickle=False) as d:
        # Match field_lab_survey.py. The 5 km border keeps off-axis views in bounds.
        x, y = float(d["x"][1599]), float(d["y"][1344])
        crs = (f"+proj=tmerc +lat_0={d['lat0']} +lon_0={d['lon0']} "
               "+k=1 +x_0=0 +y_0=0 +ellps=WGS84 +units=km")
        if not (np.isclose(d["dx"], .1) and np.isclose(d["agl"], .08)):
            raise ValueError("Expected 100 m sampling at 80 m AGL")
    geo = Transformer.from_crs(crs, 4326, always_xy=True)
    # Start on a 30 m grid with a 1.5 km halo for the terrain filters.
    v = np.linspace(-16.5, 16.5, 1101)
    lon, lat = geo.transform(*np.meshgrid(x + v, y - v))
    if lon.min() <= 77 or lon.max() >= 78 or lat.min() <= 14 or lat.max() >= 16:
        raise ValueError("The requested area exceeds N14E077 and N15E077")

    def tile(i):
        with gzip.open(source / f"N{i:02d}E077.hgt.gz") as f:
            return np.frombuffer(f.read(), ">i2").reshape(3601, 3601)

    # Neighbouring tiles share one row. Read only the required rectangle.
    raw = np.concatenate((tile(15)[:-1], tile(14)))
    row, col = (16 - lat) * 3600, (lon - 77) * 3600
    top, left = int(row.min()) - 10, int(col.min()) - 10
    subset = raw[top:int(row.max())+11, left:int(col.max())+11].astype("f")
    if subset.min() < 0:
        raise ValueError("Void in source coverage")
    return map_coordinates(subset, [row - top, col - left], order=3)


def relief(z):
    # Multi-scale hillshade with diffuse sky fill and a key from ENE.
    # South-positive raster coordinates reverse the sign of the north slope.
    def light(surface, gain):
        south, east = np.gradient(surface, 30)
        return np.tanh(gain * (south*.26 - east*.72))

    fine = gaussian_filter(z, .57)
    local = gaussian_filter(fine, 2.2)
    middle = gaussian_filter(fine, 7.5)
    regional = gaussian_filter(fine, 18)
    narrow = np.tanh((fine - local) / 3.8)
    broad = np.tanh((local - regional) / 11)
    tone = (light(fine, 9.3)*19 + light(local, 15)*16 + light(middle, 17)*14
            + narrow*22 + broad*16)
    # A small, smooth hypsometric tint. The colour overlay in flight is separate.
    tint = np.tanh((middle-453)/55 + .6*broad)
    grey = np.clip(93 + tone + 7*tint, 26, 184)
    rgb = np.stack((grey * (1.059 + .054*tint), grey, grey * (.851 - .030*tint)), axis=2)
    # Both endpoints are pixel centres in each output grid.
    channels = [zoom(c[50:-50,50:-50], 3001/1001, order=3, mode="nearest")
                for c in np.moveaxis(rgb, 2, 0)]
    return np.clip(np.stack(channels, axis=2), 0, 255).round().astype(np.uint8)


def texture(survey, rgb, image):
    # Sentinel-2 cloudless by EOX IT Services GmbH, CC BY 4.0, modified
    # Copernicus Sentinel data 2016. Feather only within its real footprint.
    with np.load(survey,allow_pickle=False) as d, np.load(image,allow_pickle=False) as s:
        x=d['x'][1599]+np.arange(-1500,1501)*.01
        y=d['y'][1344]+np.arange(1500,-1501,-1)*.01
        np.testing.assert_allclose(s['x'][6600:],x[:1641],atol=1e-6)
        np.testing.assert_allclose(s['y'][7670:4669:-1],y,atol=1e-6)
        patch=s['rgb'][7670:4669:-1,6600:].astype('f')
    luma=patch @ np.array([.29,.59,.12],dtype='f')
    assert np.isfinite(luma).all() and np.min(luma)>0
    local=gaussian_filter(luma,1.7)
    contrast=(luma-78)*1.2+.7*(luma-local)
    t=np.clip((x[1640]-x[:1641])/2.6,0,1)
    weight=(t*t*(3-2*t))[None,:,None]
    base=rgb[:,:1641].astype('f')
    result=base+weight*(contrast[...,None]-.45*(base-93))
    rgb[:,:1641]=np.clip(result,18,205).round().astype(np.uint8)
    return rgb


def build(survey, srtm, out, image=None):
    out.mkdir(exist_ok=True, parents=True)
    z = project(survey, srtm)
    raw = z[50:-50, 50:-50]
    # Low pass the actual 30 m surface before the 60 m height sampling.
    h = gaussian_filter(z, .73)[50:-50:2, 50:-50:2]
    if h.min() < 325 or h.max() > 580:
        raise ValueError("Height exceeds the 8-bit range")
    codes = np.rint(h - 325).astype(np.uint8)
    assert codes.shape == (501, 501)
    Image.fromarray(codes).save(out / "land-height.png", optimize=True)
    rgb = relief(z)
    if image is not None:
        rgb = texture(survey, rgb, image)
    assert rgb.shape == (3001, 3001, 3)
    Image.fromarray(rgb).save(out / "land.webp", quality=91, method=5)
    print(f"Elevations {raw.min():.2f} to {raw.max():.2f} m. Height texture: 325 + code metres.")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("survey", type=Path)
    parser.add_argument("srtm", type=Path)
    parser.add_argument("--image", type=Path, help="Registered 10 m Sentinel-2 cache (s2.npz)")
    parser.add_argument("--out", type=Path, default=Path(__file__).resolve().parents[2] / "docs/field-lab")
    build(**vars(parser.parse_args()))
