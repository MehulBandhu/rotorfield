"""Estimate crossing-line values from main lines only."""
from pathlib import Path
import numpy as np,pandas as pd,pyproj
R=Path(__file__).parent/'results'
src=Path.home()/'Downloads/MAGNETIC/DATABASE/XYZ/mag.XYZ'
if not (R/'lines.npz').exists():
    pieces=[]
    for d in pd.read_csv(src,header=None,skiprows=8,sep=r'\s+',usecols=[2,6,7,8,9,29],chunksize=500000):
        pieces.append(d[::3].to_numpy())
    a=np.concatenate(pieces)
    print('rows',a.shape,flush=True)
    line,az,lng,lat,h,z=a.T
    x,y=pyproj.Transformer.from_crs(4326,32643,always_xy=True).transform(lng,lat)
    np.savez(R/'lines.npz',line=line.astype(int),az=az,x=x,y=y,h=h,z=z)
d=np.load(R/'lines.npz')
line,az,x,y,h,z=[d[k] for k in d.files]
dirs=pd.Series(az%180).groupby(line).median()
tie=np.abs(dirs.reindex(line).values-135)<15
main=np.abs(dirs.reindex(line).values-45)<15
assert not set(line[main])&set(line[tie])
print(np.unique(line[tie]).size,'tie ids',np.unique(line[main]).size,'main',flush=True)
u=(y+x)/np.sqrt(2);v=(x-y)/np.sqrt(2)
# interpolate within 36 m slices and then between slices
step=36.
b=np.rint(u/step).astype(int)
key=b*1e6+v
j=np.flatnonzero(main); j=j[key[j].argsort()]
test=np.flatnonzero(tie)[::2]
test=test[(h[test]>=60)&(h[test]<115)]
m=u[test]/step; i=np.floor(m); blend=m-i
ok=np.ones(len(test),bool); pred=0.;grad=0.;edge=0.
for group,w in [(i,1-blend),(i+1,blend)]:
    p=np.searchsorted(key[j],group*1e6+v[test]).clip(1,len(j)-1)
    l=j[p-1];r=j[p];span=v[r]-v[l];alpha=(v[test]-v[l])/np.maximum(span,1.e-5)
    ok&=(b[l]==group)&(b[r]==group)&(span>180)&(span<420)&(h[l]>60)&(h[l]<115)&(h[r]>60)&(h[r]<115)&(line[l]!=line[r])
    pred=pred+w*(z[l]+alpha*(z[r]-z[l]));grad=grad+w*np.abs(z[r]-z[l])/np.maximum(span,1)
    edge+=w*alpha
test=test[ok];g=grad[ok];e=z[test]-pred[ok]
np.savez(R/'withheld.npz',x=x[test],y=y[test],line=line[test],pred=pred[ok],obs=z[test],g=g,f=edge[ok])
rows=[]
for low,high in [(0,1e6),(0,.15),(.15,.5),(.5,1.),(1.,2.),(2.,1e6)]:
    ix=(g>=low)&(g<high)
    a=e[ix];q=np.percentile(np.abs(a),[50,68,95])
    rows.append([low,high,len(a),len(np.unique(line[test][ix])),*q,np.sqrt(np.mean(a*a))])
df=pd.DataFrame(rows,columns=['min_nt_m','max_nt_m','samples','lines','med_abs','p68_abs','p95_abs','rms'])
df.to_csv(R/'map_check.csv',index=False)
print(df.to_string(index=False))
