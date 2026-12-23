"""Orthographic CAD pass for the RotorField field-test illustration.
Reads the assembled airframe components on the design computer, without exporting the meshes.
"""
from pathlib import Path
import numpy as np
from numba import njit
from PIL import Image
from math import cos,sin,sqrt,pi
from scipy.ndimage import gaussian_filter
import os
CAD=Path(os.environ.get('AIRFRAME_STL',Path.home()/'projects/testbed-wing/out/stl_aircraft'))
ELEV=.695
CE,SE=cos(ELEV),sin(ELEV)
def assembly():
    parts=[]
    for f in sorted(CAD.glob('*.stl')):
        if f.stem.startswith(('battery','fc_plate','joiner','payload','bulkhead','spine','keel','tail_servo','wing_servo_frame','root_block')):continue
        a=np.fromfile(f,offset=84,dtype=[('n','<f4',3),('v','<f4',(3,3)),('s','<u2')])['v'].astype(float)
        mat=0
        if f.stem.startswith(('nose_bumper','xt60','cartridge')):mat=1
        elif f.stem.startswith(('aileron','ruddervator','nose_ring','hatch','wing_servo')):mat=2
        elif f.stem.startswith(('nacelle','wing_root_plate','vtail_root')):mat=3
        parts.append((a,mat))
    # Motion-blurred propeller disks and nacelle hubs are schematic.
    for y in [-235,235]:
        for spec,mat in [([(165,1),(168,9),(181,14.7),(200,15),(208,15)],1), ([(191,15.2),(196,15.2)],4)]:
            arr=[]
            for (x1,r1),(x2,r2) in zip(spec,spec[1:]):
                for i in range(36):
                    b=[]
                    for x,r,h in [(x1,r1,i),(x1,r1,i+1),(x2,r2,i+1),(x2,r2,i)]:
                        b.append([x,y+r*cos(2*pi*h/36),42+r*sin(2*pi*h/36)])
                    arr.extend([b[:3],[b[0],*b[2:]]])
            parts.append((np.array(arr),mat))
    all_tri=[];all_n=[];all_m=[]
    for a,mat in parts:
        a=(a-[477,0,0])*[-1,-1,1]
        normal=np.cross(a[:,1]-a[:,0],a[:,2]-a[:,0])
        area=np.linalg.norm(normal,axis=1)
        good=area>1e-8
        a=a[good];normal=normal[good]/area[good,None]
        # Merge the normals of neighbouring facets along each continuous surface only.
        _,idx=np.unique(a.reshape(-1,3).round(3),axis=0,return_inverse=True)
        idx=idx.ravel()
        n=np.repeat(normal,3,0)
        sums=np.zeros((idx.max()+1,3))
        np.add.at(sums,idx,n)
        nn=sums[idx]; nn/=np.maximum(1e-8,np.linalg.norm(nn,axis=1,keepdims=True))
        ok=(nn*n).sum(1)>.92
        n[ok]=nn[ok]
        all_tri.append(a)
        all_n.append(n.reshape((-1,3,3)))
        all_m.append(np.full(len(a),mat,'i4'))
    return np.concatenate(all_tri),np.concatenate(all_n),np.concatenate(all_m)
@njit(cache=True)
def raster(tris,ns,mats,depth,diffuse):
    n=depth.shape[0]
    for k in range(tris.shape[0]):
        a,b,c=tris[k]
        det=(b[0]-a[0])*(c[1]-a[1])-(b[1]-a[1])*(c[0]-a[0])
        if abs(det)<1e-8:continue
        u,v,w=ns[k]
        for y in range(max(0,int(np.ceil(min(a[1],b[1],c[1])))),min(n,int(max(a[1],b[1],c[1]))+1)):
            for x in range(max(0,int(np.ceil(min(a[0],b[0],c[0])))),min(n,int(max(a[0],b[0],c[0]))+1)):
                s=((x-a[0])*(c[1]-a[1])-(y-a[1])*(c[0]-a[0]))/det
                t=((y-a[1])*(b[0]-a[0])-(x-a[0])*(b[1]-a[1]))/det
                r=1.-s-t
                if min(r,s,t)<-1e-7:continue
                z=a[2]*r+b[2]*s+c[2]*t
                if z<depth[y,x]:continue
                depth[y,x]=z
                nx=u[0]*r+v[0]*s+w[0]*t
                ny=u[1]*r+v[1]*s+w[1]*t
                nz=u[2]*r+v[2]*s+w[2]*t
                length=max(sqrt(nx*nx+ny*ny+nz*nz),1e-8)
                nx/=length;ny/=length;nz/=length
                if nz<0:nx=-nx;ny=-ny;nz=-nz
                # Key, cool rim, and broad reflections from two studio softboxes.
                light=.42+.54*max(0.,-.35*nx-.78*ny+.515*nz)+.09*max(0.,nx)
                spec=50*max(0.,-.198*nx-.45*ny+.871*nz)**26
                rim=50*max(0.,.73*nx-.6*ny+.32*nz)**4+18*(1-nz)**2
                X=u[3]*r+v[3]*s+w[3]*t
                Y=abs(u[4]*r+v[4]*s+w[4]*t)
                Z=u[5]*r+v[5]*s+w[5]*t
                m=mats[k]
                if Y>648 or (615<Y<628) or (X<-535 and Z>64):m=4
                if (632<Y<646) or (X<-550 and 44<Z<56):m=1
                if X>287 and X<305:m=1
                if X>305 and X<313:m=4
                if X<-100 and X>-116:m=1
                if X<-116 and X>-137:m=4
                re,gr,bl=248.,250.,255.
                if m==1:re,gr,bl=33.,46.,63.
                elif m==2:re,gr,bl=165.,180.,193.
                elif m==3:re,gr,bl=70.,87.,104.
                elif m==4:re,gr,bl=255.,111.,41.
                diffuse[y,x,0]=re*light+spec+rim*.45
                diffuse[y,x,1]=gr*light+spec+rim*.81+9*(1-light)
                diffuse[y,x,2]=bl*light+spec+rim+30*(1-light)
@njit(cache=True)
def occlude(depth,diffuse,screen,offs,rot,org,scale):
    n=len(depth)
    for y in range(n):
        for x in range(n):
            z=depth[y,x]
            if z<-9000:continue
            shade=0.
            for i,j in offs:
                if x+i<=0 or y+j<=0 or x+i>=n or y+j>=n:continue
                diff=depth[y+j,x+i]-z
                if 1.<diff<110:shade+=min(.95,diff/(4+sqrt(i*i+j*j)))
            ao=np.exp(-.75*shade/len(offs))
            for k in range(3):screen[y,x,k]=min(255,diffuse[y,x,k]*ao)
            screen[y,x,3]=255
    for sign in (-1,1):
        loc=org+np.array([293.,sign*235.,42.])@rot*scale
        for j in range(max(0,int(loc[1]-137*scale)),min(n,int(loc[1]+137*scale))):
            for i in range(max(0,int(loc[0]-137*scale)),min(n,int(loc[0]+137*scale))):
                if abs(rot[0,2])<.02:continue
                xx=(i-loc[0])/scale;yy=(j-loc[1])/scale
                zz=-(xx*rot[0,0]+yy*rot[0,1])/rot[0,2]
                r=sqrt(xx*xx+yy*yy+zz*zz)
                if r<19 or r>129 or loc[2]+zz*scale<depth[j,i]:continue
                alpha=.12*(1-abs(r-98)/125)+.09*np.exp(-((r-126)/1.9)**2)
                am=screen[j,i,3]/255.
                for c in range(3):screen[j,i,c]=(alpha*184+am*(1-alpha)*screen[j,i,c])/(alpha+am*(1-alpha))
                screen[j,i,3]=255*(alpha+am*(1-alpha))
class Aircraft:
    def __init__(self):
        self.v,self.n,self.mat=assembly()
        self.offs=np.array([(int(r*cos(i*.785)),int(r*sin(i*.785))) for r in [3,8,19,38] for i in range(8)])
    def render(self,yaw,roll=0.,pitch=.045,n=900):
        # Nose is +x, port wing +y. Projection is right, down, towards viewer.
        p=roll;r=pitch;t=yaw
        rot=np.array([[1,0,0],[0,cos(p),sin(p)],[0,-sin(p),cos(p)]])@np.array([[cos(r),0,sin(r)],[0,1,0],[-sin(r),0,cos(r)]])@np.array([[cos(t),sin(t),0],[-sin(t),cos(t),0],[0,0,1.]])@np.array([[1.,0,0],[0,-SE,-CE],[0,-CE,SE]])
        org=np.array([.5*n,.5*n,0.])
        scale=n/1880
        a=(self.v.reshape(-1,3)@rot*scale+org).reshape(self.v.shape)
        ns=np.concatenate([(self.n.reshape(-1,3)@rot).reshape(self.n.shape),self.v],axis=2)
        depth=np.full((n,n),-10000.,'f')
        ds=np.zeros((n,n,3),'f')
        out=np.zeros((n,n,4),'u1')
        raster(a,ns,self.mat,depth,ds)
        occlude(depth,ds,out,self.offs,rot,org,scale)
        return Image.fromarray(out)
if __name__=='__main__':
    import time
    plane=Aircraft()
    out=Image.new('RGB',(1100,760),'#11203c')
    for i,angle in enumerate([-.47,.52,1.83,3.8]):
        st=time.time()
        im=plane.render(angle,.10, n=1300).resize((530,530),Image.Resampling.LANCZOS)
        out.paste(im,(550*(i%2)+10,380*(i//2)-80),im)
        print(time.time()-st)
    out.save('wing.png')

