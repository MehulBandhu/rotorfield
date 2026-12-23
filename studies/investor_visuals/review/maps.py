"""Orthographic EMAG2 globe and the fixed two-map sampling experiment."""
from pathlib import Path
from argparse import ArgumentParser
import csv
import numpy as np
import rasterio
from rasterio.enums import Resampling
from pyproj import Transformer
from scipy.ndimage import map_coordinates
from PIL import Image, ImageDraw
import netCDF4

ROOT = Path(__file__).resolve().parents[3]
OUT = ROOT / "docs/assets"
BG = (7, 13, 33)
IVORY = (248, 245, 224)
ICE = (106, 242, 246)
GOLD = (255, 207, 120)
COLORS = np.array([(154, 248, 232), (46, 165, 197), (35, 80, 137), (17, 35, 77),
                   (74, 48, 88), (172, 79, 97), (244, 143, 100), (255, 226, 155)])
CX, CY = Transformer.from_crs(4326, 32643, always_xy=True).transform(76.770023, 13.772638)
CY += 12000
TO_LL = Transformer.from_crs(32643, 4326, always_xy=True)
PIVOT = (2600, -1800)

def tint(z, limit=350, knee=55):
    v = np.arcsinh(z/knee)/np.arcsinh(limit/knee)
    ramp = [-1, -.62, -.32, 0, .26, .56, .8, 1]
    return np.stack([np.interp(v, ramp, c) for c in COLORS.T], axis=-1)

def shores(path):
    with netCDF4.Dataset(path) as ds:
        a = {k: np.array(x[:]) for k, x in ds.variables.items()}
    dx = a["Relative_longitude_from_SW_corner_of_bin"].view("uint16") / 65535
    dy = a["Relative_latitude_from_SW_corner_of_bin"].view("uint16") / 65535
    size = int(a["Bin_size_in_minutes"][0])/60
    n = int(360/size)
    for i, (offset, count) in enumerate(zip(a["Id_of_first_segment_in_a_bin"], a["N_segments_in_a_bin"])):
        for j in range(offset, offset+count):
            poly = a["Id_of_GSHHS_ID"][j]
            code = a["Embedded_npts_levels_exit_entry_for_a_segment"][j]
            if a["The_km_squared_area_of_polygons"][poly] < 1400 or (code>>6)&7 not in (1,5):
                continue
            start = a["Id_of_first_point_in_a_segment"][j]
            sl = slice(start, start + (code>>9))
            yield np.deg2rad([(i%n + dx[sl])*size, 90-(i//n+1-dy[sl])*size])

def hero(field, gsi, coast):
    w, h = 3000, 1224
    x0, y0, r = 858, 685, 622
    lon0, lat0 = np.radians([49, 16])
    s, c = np.sin(lat0), np.cos(lat0)
    y, x = np.ogrid[:h, :w]
    u, v = (x-x0)/r, (y0-y)/r
    rho = np.hypot(u, v)
    z = np.sqrt(np.maximum(0, 1-rho**2))
    la = np.arcsin(np.clip(z*s + v*c, -1, 1))
    lo = lon0 + np.arctan2(u, z*c-v*s)
    grid = map_coordinates(field, [(90+np.degrees(la))*30-.5,
                                     np.degrees(lo)%360*30-.5], order=1, mode="grid-wrap")
    rgb = tint(grid, 310, 38)
    rgb[~np.isfinite(grid)] = (63, 73, 94)
    rim = np.exp(-np.abs(rho-1)*68)
    shade = .55 + .59*z + .2*v - .07*u
    globe = rgb*shade[...,None] + rim[...,None]*[65, 121, 164]
    bg = (BG + np.exp(-np.abs(rho-1)*10)[...,None]*[5, 16, 45] + rim[...,None]*[20, 42, 72])
    canvas = Image.fromarray(np.uint8(np.clip(np.where((rho<=1)[...,None], globe, bg),0,255)))
    d = ImageDraw.Draw(canvas, "RGBA")
    def proj(a, b):
        p, q = np.cos(b)*np.sin(a-lon0), c*np.sin(b)-s*np.cos(b)*np.cos(a-lon0)
        return x0+r*p, y0-r*q, s*np.sin(b)+c*np.cos(b)*np.cos(a-lon0)
    def arc(a, b, color, lw):
        px, py, visible = proj(a,b)
        valid = np.flatnonzero(visible > 0)
        for k in np.split(valid, np.flatnonzero(np.diff(valid)!=1)+1):
            if len(k)>1:
                d.line(list(zip(px[k], py[k])), color, lw)
    for deg in range(0, 360, 15):
        arc(np.full(361,np.radians(deg)), np.linspace(-np.pi/2,np.pi/2,361), (158,194,255,60),2)
    for deg in range(-75,76,15):
        arc(np.linspace(0,2*np.pi,721), np.full(721,np.radians(deg)), (158,194,255,60),2)
    for a,b in shores(coast):
        arc(a,b,(229,244,255,190),2)
    d.ellipse((x0-r,y0-r,x0+r,y0+r),(0,0,0,0),(170,232,255,175),2)
    with rasterio.open(gsi) as src:
        assert src.crs.to_epsg()==32643 and src.width==5055 and src.height==5944
        nh = 1008
        nw = round(nh*src.width/src.height)
        block = src.read(1, out_shape=(nh,nw), masked=True, resampling=Resampling.bilinear).filled(np.nan)
        bounds = src.bounds
    west, north = 1930, (h-nh)//2
    valid = np.isfinite(block)
    region = tint(np.nan_to_num(block), 650, 42)
    panel = np.asarray(canvas).copy()
    panel[north:north+nh,west:west+nw][valid] = region[valid].clip(0,255).astype('uint8')
    canvas = Image.fromarray(panel)
    d = ImageDraw.Draw(canvas, "RGBA")
    corners = [(bounds.left,bounds.top),(bounds.right,bounds.top),
               (bounds.right,bounds.bottom),(bounds.left,bounds.bottom)]
    pts = [proj(*np.radians(TO_LL.transform(a,b)))[:2] for a,b in corners]
    d.line(pts+[pts[0]],IVORY,3)
    for idx, yy in [(1,north),(2,north+nh)]:
        d.line([pts[idx],(west,yy)],(219,231,249,145),2)
    for i,j in [(0,0),(1,0),(0,1),(1,1)]:
        xx, yy = west+i*nw, north+j*nh
        d.line([(xx+(1-2*i)*34,yy),(xx,yy),(xx,yy+(1-2*j)*34)],(240,244,255,200),3)
    scale = nw/(bounds.right-bounds.left)
    xx,yy = west+(CX-bounds.left)*scale,north+(bounds.top-CY)*scale
    rad = scale*10000
    box = (xx-rad,yy-rad,xx+rad,yy+rad)
    d.rectangle(box,outline=BG,width=8)
    d.rectangle(box,outline=IVORY,width=4)
    canvas.resize((2000,816),Image.Resampling.LANCZOS).save(OUT/'rf-earth.png', optimize=True)

def search(field, gsi):
    with rasterio.open(gsi) as src:
        assert src.crs.to_epsg()==32643
        i,j = src.index(CX,CY)
        window = rasterio.windows.Window(j-520,i-520,1040,1040)
        local = src.read(1,window=window,masked=True).filled(np.nan)
        inv = ~src.window_transform(window)
    def sample(x, y, source):
        if source == 'GSI':
            col,row = inv*(CX+x,CY+y)
            return map_coordinates(local, [row-.5,col-.5],order=1)
        lon,lat = TO_LL.transform(CX+x,CY+y)
        return map_coordinates(field, [(lat+90)*30-.5,lon*30-.5],order=1)

    step = np.arange(-500,501,250)
    path = np.array([(u,v) for i,v in enumerate(step[::-1]) for u in (step if i%2==0 else step[::-1])])
    centers = np.arange(-10000,10001,200)
    x,y = np.meshgrid(centers,centers[::-1])
    target = (x==PIVOT[0]) & (y==PIVOT[1])
    obs = sample(*(path+PIVOT).T,'GSI')+np.random.default_rng(20261221).normal(0,21,len(path))
    with (ROOT/'docs/evidence/tile-search.csv').open() as f:
        ref = {(a['map'],int(a['n'])):a for a in csv.DictReader(f)}
    for source in ['EMAG2','GSI']:
        pred = np.array([sample(x+u,y+v,source) for u,v in path])
        assert np.isfinite(pred).all()
        masks = []
        for n in range(1,len(path)+1):
            delta = obs[:n,None,None]-pred[:n]
            rss = np.square(delta-delta.mean(0)).sum(0)
            weights = np.exp((rss.min()-rss)/(2*21**2))
            weights /= weights.sum()
            high = np.sort(weights.ravel())[::-1]
            threshold = high[np.searchsorted(high.cumsum(),.95)]
            inside = weights>=threshold
            row = ref[(source,n)]
            assert int(inside.sum())==int(row['candidates']), (source,n,inside.sum())
            assert str(bool(inside[target].item())) == row['true_center_in_set']
            np.testing.assert_allclose([np.sqrt(rss.min()/n),weights[target].item()],
                                       [float(row['best_rms_nT']),float(row['true_weight'])],rtol=1e-6)
            masks.append(inside)
        print(source,'centres, n = 20, 21, 25:',*[masks[k-1].sum() for k in (20,21,25)])
        pg = np.linspace(-10100,10100,808)
        yield path, sample(*np.meshgrid(pg,pg[::-1]),source), masks

if __name__ == "__main__":
    parser = ArgumentParser()
    parser.add_argument("emag",type=Path)
    parser.add_argument("gsi",type=Path)
    parser.add_argument("coast",type=Path)
    parser.add_argument("--only", choices=['earth','search'])
    args = parser.parse_args()
    a = np.load(args.emag)['data'].reshape(5400,10800,5)
    np.testing.assert_allclose(a[0,:2,0],[1/60,3/60])
    np.testing.assert_allclose(a[0,0,1],-90+1/60)
    field = a[:,:,3].copy()
    del a
    field[field>=99990]=np.nan
    if args.only != "search":
        hero(field,args.gsi,args.coast)
    if args.only != "earth":
        from motion import animate_search
        animate_search(list(search(field,args.gsi)))
