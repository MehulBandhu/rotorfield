"""Read-only spatial support check; no survey extrapolation or coefficient fitting."""
from pathlib import Path
import os
from itertools import combinations
import json
import numpy as np
import pandas as pd
from scipy.spatial import cKDTree
import rasterio
from pyproj import Transformer,Geod

ROOT=Path(__file__).resolve().parent;O=ROOT/'reference_check';O.mkdir(exist_ok=True)
rows=[];D={};geod=Geod(ellps='WGS84')
for n in [44,45,46,47]:
 d=pd.read_csv(ROOT/f'results/flight_{n}_native.csv')
 z=d[(d.armed==1)&(d.discharge_a>12)&(d.height_m>=2)].dropna(subset=['latitude','longitude'])
 rows.append(dict(flight=n,latitude=z.latitude.median(),longitude=z.longitude.median(),
  median_reported_hacc_m=z.gps_hacc_m.median(),sample_count=len(z)))
 D[n]=z
s=pd.DataFrame(rows);frame=Transformer.from_crs('EPSG:4326','EPSG:32643',always_xy=True)
def xy(d):return np.column_stack(frame.transform(d.longitude.to_numpy(),d.latitude.to_numpy()))
pairs=[]
for a,b in combinations([44,45,46,47],2):
 ra=s[s.flight==a].iloc[0];rb=s[s.flight==b].iloc[0]
 _,_,distance=geod.inv(ra.longitude,ra.latitude,rb.longitude,rb.latitude)
 closest=cKDTree(xy(D[b])).query(xy(D[a]))[0].min()
 pairs.append(dict(flight_a=a,flight_b=b,site_median_separation_m=distance,
  nearest_recorded_high_sample_m=closest,
  note='Positions are reported GPS, not surveyed truth. This checks horizontal proximity only.'))
s.to_csv(O/'sites.csv',index=False);pd.DataFrame(pairs).to_csv(O/'cross_flight_separations.csv',index=False)
source=Path(os.environ.get('GSI_TMI_GRID', Path.home()/'Downloads/MAGNETIC/GRIDS/GEOTIFF/TAIL_TMI_GE.tiff')).expanduser()
with rasterio.open(source) as r:
 tx=Transformer.from_crs('EPSG:4326',r.crs,always_xy=True)
 x,y=tx.transform(s.longitude.to_numpy(),s.latitude.to_numpy());bounds=r.bounds
 inside=(x>=bounds.left)&(x<=bounds.right)&(y>=bounds.bottom)&(y<=bounds.top)
 dx=np.maximum(np.maximum(bounds.left-x,x-bounds.right),0)
 dy=np.maximum(np.maximum(bounds.bottom-y,y-bounds.top),0)
 gap=np.hypot(dx,dy)
 info={'source':str(source),'crs':str(r.crs),'pixel_size_m':list(r.res),'projected_bounds':list(bounds),
  'sites':[dict(flight=int(n),inside_bounding_rectangle=bool(i),distance_to_bounding_rectangle_m=float(v)) for n,i,v in zip(s.flight,inside,gap)],
  'interpretation':'All four sites are outside the existing Block8 raster bounding rectangle, hence outside its valid survey support. Distance is to rectangle, not nearest valid survey sample. No values extrapolated.',
  'coverage_limit':'Specific NGDR/other survey coverage of these sites has not been verified.'}
(O/'existing_map_coverage.json').write_text(json.dumps(info,indent=2))
assert not inside.any() and min(gap)>60000
assert min(p['nearest_recorded_high_sample_m'] for p in pairs)>90
print(s.round(6).to_string(index=False));print(pd.DataFrame(pairs).round(2).to_string(index=False));print(json.dumps(info,indent=2))
