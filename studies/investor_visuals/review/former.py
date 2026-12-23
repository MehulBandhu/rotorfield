"""Direct orthographic CAD projections. Runs without a GPU or window server."""
import sys
from pathlib import Path
import numpy as np
import pyvista as pv
from numba import njit
from PIL import Image
from scipy.ndimage import gaussian_filter

@njit
def project(tri,norm,w,h):
    z=np.full((h,w),-1e4,dtype=np.float32)
    normal=np.zeros((h,w,3),dtype=np.float32)
    for i in range(len(tri)):
        a,b,c=tri[i]
        u=b-a
        v=c-a
        det=u[0]*v[1]-u[1]*v[0]
        if abs(det)<1.e-7:
            continue
        for y in range(max(0,int(min(a[1],b[1],c[1]))),min(h,int(max(a[1],b[1],c[1]))+1)):
            for x in range(max(0,int(min(a[0],b[0],c[0]))),min(w,int(max(a[0],b[0],c[0]))+1)):
                r=((x-a[0])*v[1]-(y-a[1])*v[0])/det
                s=((y-a[1])*u[0]-(x-a[0])*u[1])/det
                if min(r,s,1-r-s)<-1e-7:
                    continue
                depth=a[2]+r*u[2]+s*v[2]
                if depth>z[y,x]:
                    z[y,x]=depth
                    for k in range(3):
                        normal[y,x,k]=norm[i,0,k]*(1-r-s)+norm[i,1,k]*r+norm[i,2,k]*s
    return z,normal

def unit(a):
    return a/np.linalg.norm(a)

def view(model,direction,up):
    w,h=1800,1460
    z=unit(direction)
    x=unit(np.cross(up,z))
    R=np.stack([x,np.cross(x,z),z]).T
    coords=(model.points-model.center)@R
    coords-=np.mean([coords.min(0),coords.max(0)],axis=0)
    coords=coords*(h/66)+[w/2,h/2,0]
    faces=model.faces.reshape(-1,4)[:,1:]
    depth,norm=project(coords[faces],(model.point_normals@R)[faces],w,h)
    active=depth>-1e3
    dim=np.zeros_like(depth)
    for radius,weight in [(5,.33),(20,.4),(55,.45)]:
        test=gaussian_filter(np.where(active,depth,0),radius)
        dim+=weight*np.clip((test-depth)/radius,0,1)
    nx,ny,nz=np.moveaxis(norm,-1,0)
    intensity=np.maximum(-.53*nx-.62*ny+.57*nz,0)
    rim=np.maximum(.83*nx-.49*ny+.26*nz,0)
    hi=np.maximum(-.29*nx-.35*ny+.89*nz,0)**34
    rgb=np.zeros_like(norm)
    for k in range(3):
        rgb[:,:,k]=(np.array([32,48,79])[k]+intensity*[165,169,170][k]+rim*[55,100,156][k]+hi*49)
    rgb*=np.exp(-dim[...,None])
    rgb[~active]=(7,13,33)
    return np.uint8(np.clip(rgb,0,255))

def render(source):
    m=pv.read(source)
    assert m.n_cells==85596
    np.testing.assert_allclose(np.reshape(m.bounds,(3,2))[:,1]-np.reshape(m.bounds,(3,2))[:,0],
                               [51.2,51.2,24.4],atol=.01)
    m=m.compute_normals(split_vertices=True,feature_angle=38)
    panels=[view(m,(.54,-1,.8),(0,0,1)),view(m,(-.32,.8,-1.35),(0,0,-1))]
    img=Image.fromarray(np.hstack(panels)).resize((1800,730),Image.Resampling.LANCZOS)
    img.save(Path(__file__).resolve().parents[3]/'docs/assets/rf-former.png',optimize=True)

if __name__=="__main__":
    render(sys.argv[1])
