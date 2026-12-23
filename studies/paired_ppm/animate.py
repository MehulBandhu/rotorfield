"""Render the same selected trial and population summaries on one common distance axis."""
from figure import *
from PIL import ImageChops
from scipy.ndimage import map_coordinates
from concurrent.futures import ThreadPoolExecutor
from time import monotonic
import math
a=np.load(R/'example.npz')
paths=[a[k] for k in ['truth','VIOnone','VIO5Hz-25']]
truth=paths[0];s=a['s'];tm=a['t']
pop=np.load(R/'test.npz')
curves=np.array([np.percentile(pop['VIO'+k][:,:501],[50,95],axis=0) for k in ['none','5Hz-25']])
grid=np.load(R/'grid.npy',mmap_mode='r')
S=1.5
H=522
panels=[(68,88,662,H),(777,88,590,H)]
origin=np.mean([truth[0],truth[-1]],axis=0)
# 37.5 m grid. Interpolation changes display pixel size only.
mpp=[12200/H,355/H]
lut=np.array([[25,77,125],[61,128,177],[145,189,221],[212,230,242],[249,249,247],[250,227,202],[241,175,129],[211,103,65],[159,45,38]],float)
def colour(z):
    return np.stack([np.interp(z,np.linspace(-280,280,len(lut)),c) for c in lut.T],axis=-1).astype('uint8')
def basemap(k):
    l,b,w,h=panels[k]
    x,y=origin/37.5
    px=x+(np.arange(round(w*S))/S-w/2)*mpp[k]/37.5
    py=y-(np.arange(round(h*S))/S-h/2)*mpp[k]/37.5
    j,i=np.meshgrid(py,px,indexing='ij')
    z=map_coordinates(grid,[j,i],order=1)
    assert np.isfinite(z).all()
    return Image.fromarray(colour(z))
overview=basemap(0)
def zoom(center):
    w=round(panels[1][2]*S);h=round(H*S)
    xx,yy=center/37.5;ix,iy=int(xx)-9,int(yy)-9
    small=grid[iy:iy+19,ix:ix+19][::-1]
    u=xx-ix+.5;v=iy+18-yy+.5
    dx=mpp[1]/S*w/75;dy=mpp[1]/S*h/75
    return Image.fromarray(colour(small)).transform((w,h),Image.Transform.EXTENT,(u-dx,v-dy,u+dx,v+dy),Image.Resampling.BILINEAR)
def tail(a,path,end,col,k):
    if len(path)>1:
        a.line(path,W,7 if k else 5)
        a.line(path,col,3.6 if k else 2.8)
def plane(a,xy,ds,r,c):
    d=ds/np.linalg.norm(ds);perp=np.array([-d[1],d[0]])
    corners=[xy+d*i*r+perp*j*r for i,j in [(1.22,0),(-.91,.78),(-.54,0),(-.91,-.78),(1.22,0)]]
    a.line(corners,W,6)
    a.d.polygon([a.p(*v) for v in corners],fill=c)
def baselayer():
    c=Canvas(1920,1080,S)
    c.txt(68,45,'GSI   ·   Block 8',31,K,bold=True)
    c.txt(777,45,'× 34.4',31,K,bold=True)
    c.txt(1367,45,'N ↑',25,M,'rm')
    c.txt(1444,45,'5 Hz     ·     σ = 25 nT',27,M)
    c.im.paste(overview,c.p(68,88))
    for j,cl in enumerate([K,O,B]):
        y=114+124*j
        if j==0:
            plane(c,np.array([1452.,y]),np.array([1.,0.]),12,K)
        else:c.dot(1452,y,10,cl)
        c.txt(1481,y,['Distance','VIO model','VIO model + PPM'][j],29,cl,bold=True)
    c.txt(1444,509,'ΔB   (nT)',24,M)
    bar=colour(np.linspace(-280,280,round(S*390)))[None,:,:]
    c.im.paste(Image.fromarray(bar).resize(c.p(390,17)),c.p(1444,543))
    for x,b,align in [(1444,'−280','lm'),(1639,'0','mm'),(1834,'+280','rm')]:
        c.txt(x,587,b,22,M,align)
    c.line([(68,652),(1852,652)],L,1.5)
    for j,(l,r,high) in enumerate(axes):
        c.txt(l,703,'P50   (m)' if not j else 'P95   (m)',30,K,bold=True)
        c.txt(r,703,'n = 500',25,M,'rm')
        for tick in np.linspace(0,high,5):
            y=979-223*tick/high
            c.line([(l,y),(r,y)],M if tick==0 else L,1.4)
            c.txt(l-15,y,int(tick),24,M,'rm')
        for tick in range(0,11,2):
            x=l+(r-l)*tick/10.
            c.txt(x,1012,str(tick),23,M,'mm')
        c.txt((l+r)/2,1046,'km',24,K,'mm')
    return c.im
axes=[(121,819,80),(1073,1771,180)]
base=baselayer()
def frame(progress):
    c=Canvas.__new__(Canvas);c.s=S;c.im=base.copy();c.d=ImageDraw.Draw(c.im)
    u=progress*10000;ix=np.clip(s.searchsorted(u),1,len(s)-1)
    alpha=(u-s[ix-1])/(s[ix]-s[ix-1]);pos=[p[ix-1]+alpha*(p[ix]-p[ix-1]) for p in paths]
    direction=truth[ix]-truth[ix-1]
    c.im.paste(zoom(pos[0]),c.p(*panels[1][:2]))
    colors=[K,O,B]
    for k,(l,y,w,h) in enumerate(panels):
        centre=pos[0] if k else origin;mid=np.array([l+w*.5,y+h*.5])
        def xy(p):return (p-centre)*[1/mpp[k],-1/mpp[k]]+mid
        if k==0:
            tour=xy(truth[::7]);c.line(tour,'#a2a3a8',1.8)
            c.dot(*xy(truth[0]),6.5,W,K,2.8)
        for j in range(3 if k else 1):
            xx,yy=xy(pos[j])
            if k:
                tr=xy(np.vstack([paths[j][max(0,ix-125):ix],pos[j]]))
                valid=(tr[:,0]>l+4)&(tr[:,0]<l+w-4)&(tr[:,1]>y+4)&(tr[:,1]<y+h-4)
                tr=tr[(np.flatnonzero(~valid)[-1]+1 if not valid.all() else 0):]
            else:
                tr=xy(np.vstack([truth[:ix:5],pos[0]]))
            tail(c,tr,pos[j],colors[j],k)
        if not k:
            x,y1=xy(pos[0]);c.dot(x,y1,18,None,K,2);c.dot(x,y1,15,None,W,2)
            plane(c,np.array([x,y1]),direction*[1,-1],10,K)
        else:
            for j in [1,2,0]:
                x,y1=xy(pos[j])
                if j: c.dot(x,y1,10,colors[j],W,2.75)
                else:plane(c,np.array([x,y1]),direction*[1,-1],13,K)
        xx=l+23;yy=y+h-23;length=[2000,50][k]/mpp[k]
        for col,sw in [(W,7),(K,3)]:
            c.line([(xx,yy-8),(xx,yy),(xx+length,yy),(xx+length,yy-8)],col,sw)
        c.d.text(c.p(xx,yy-25),['2 km','50 m'][k],font=font(round(21*S),True),fill=K,stroke_width=round(2*S),stroke_fill=W,anchor='lm')
        c.d.rectangle(c.p(l,y,l+w,y+h),outline='#b7c3cb',width=round(1.05*S))
    for j,col in enumerate(colors):
        v=(f'{u/1000:.2f} km' if not j else f'{np.linalg.norm(pos[j]-pos[0]):.1f} m')
        c.txt(1480,175+124*j,v,46,col,bold=True)
    for j,(l,r,high) in enumerate(axes):
        final=progress*500;end=int(final)
        qs=np.r_[np.arange(end),final]
        xs=l+(r-l)*qs/500
        for i,col in enumerate([O,B]):
            vals=np.interp(qs,np.arange(501),curves[i,j])
            ys=979-223*vals/high
            c.line(np.stack([xs,ys],axis=1),col,3.5)
            c.dot(xs[-1],ys[-1],6.8,col,W,1.7)
            if progress>=1.:
                c.txt(r+16,ys[-1]+(0 if j==0 else 10 if i==0 else -10),f'{vals[-1]:.0f}',24,col,bold=True)
    return c.im
def render():
    out=OUT/'ppm-drift.mp4'
    ff=subprocess.Popen(['ffmpeg','-loglevel','error','-y','-f','rawvideo','-s','2880x1620','-pix_fmt','rgb24','-r','30','-i','-','-vf','scale=1920:1080:flags=lanczos:out_color_matrix=bt709,format=yuv420p','-colorspace','bt709','-color_primaries','bt709','-color_trc','bt709','-c:v','libx264','-preset','veryfast','-crf','16','-threads','4','-movflags','+faststart',str(out)],stdin=subprocess.PIPE)
    t0=monotonic()
    for i in range(720):
        v=frame(min(1,max(0,(i-14)/630.)))
        ff.stdin.write(v.tobytes())
        if i%120==0:print(i,round(monotonic()-t0),flush=True)
    ff.stdin.close();assert ff.wait()==0
    frame(1).resize((1920,1080),Image.Resampling.LANCZOS).save(OUT/'ppm-drift.png')
if __name__=='__main__':
    if 'render' in sys.argv:render()
    else:
        for k in [0,.47,.76,1.]:
            frame(k).resize((1152,648),Image.Resampling.LANCZOS).save(R/f'frame-{int(k*100)}.png')

