from pathlib import Path
import numpy as np, pandas as pd, rasterio, hashlib, json
from scipy.ndimage import map_coordinates, gaussian_filter, minimum_filter
R=Path(__file__).parent/'results'
R.mkdir(exist_ok=True)
src=Path.home()/'Downloads/MAGNETIC/GRIDS/GEOTIFF/TAIL_TMI_GE.tiff'
rng=np.random.default_rng(6479922)
with rasterio.open(src) as f:
    assert f.crs.to_epsg()==32643 and f.transform.a==37.5 and f.transform.e==-37.5
    z=f.read(1,masked=True).filled(np.nan)[::-1].astype('f').copy()
    x0,y0=f.xy(f.height-1,0)
np.save(R/'grid.npy',z)
valid=minimum_filter(np.isfinite(z).view(np.uint8),size=383,mode='constant')
# A 12.6 km lattice, independent of measurement outcomes
pilot=np.load(R.parent.parent/'ppm_speed_study/results/prepared.npz')['paths'][[0,5,10],1:,2500]*1000
dy,dx=np.gradient(gaussian_filter(z,1.3),37.5)
g=np.hypot(dx,dy)
np.save(R/'gradient.npy',g)
# derivative of Gaussian smoothed grid as a first-order height sensitivity
from scipy.fft import rfft2,irfft2,rfftfreq,fftfreq
kk=2*np.pi*np.hypot(fftfreq(len(z),37.5)[:,None],rfftfreq(z.shape[1],37.5)).astype('f')
dz=irfft2(-kk*rfft2(np.nan_to_num(z))*np.exp(-25*kk),s=z.shape)
np.save(R/'dz.npy',dz.astype('f'))
centers=[]
for j in range(230,len(z)-200,336):
    for i in range(220,z.shape[1]-200,336):
        if not valid[j,i] or np.min(np.linalg.norm(pilot-[37.5*i,37.5*j],axis=1))<13000:continue
        centers.append((i*37.5,j*37.5,np.median(g[j-104:j+105:3,i-104:i+105:3])))
print('valid centers',len(centers))
rows=[]
for band,c in enumerate(np.array_split(np.asarray(sorted(centers,key=lambda a:a[2])),3)):
    for k,(x,y,grad) in enumerate(rng.permutation(c)[:40]):
        dev=k<[6,7,7][band]
        rows.append([int(not dev),x,y,grad,band,(k+band)%2,rng.uniform(0,2*np.pi),int(x//30000)+10*int(y//30000)])
df=pd.DataFrame(rows,columns='test x y gradient band turn angle cluster'.split()).sort_values(['test','x','y']).reset_index(drop=True)
print(df.groupby(['test','band','turn']).size())
assert len(df)==120 and df.test.sum()==100
df.to_csv(R/'routes.csv',index_label='id')
json.dump(dict(sha256=hashlib.sha256(src.read_bytes()).hexdigest(),e0=x0,n0=y0,cell=37.5,source=src.name,crs=32643),open(R/'source.json','w'))

