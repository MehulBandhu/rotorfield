"""Plot precession and free induction at two time scales.

Run from the repository with Python, NumPy, Matplotlib, ffmpeg and img2webp.
--proof DIR makes small verification frames, --out DIR writes all three deliverables.
See docs/ppm-notes.md for provenance and assumptions.
"""
import argparse
import math
from pathlib import Path
import subprocess
from tempfile import TemporaryDirectory

import matplotlib as mpl
mpl.use('Agg')
from matplotlib.backends.backend_agg import FigureCanvasAgg
from matplotlib.figure import Figure
from matplotlib.lines import Line2D
from matplotlib.patches import Circle, Polygon
from matplotlib.collections import PolyCollection
import numpy as np

BASE = Path(__file__).resolve().parents[2]
NAME = 'ppm-precession'
# First accepted row of the November PPM0009 survey, not sampled coil voltages.
F = 1783.42303
FIELD = 41887.612
TAU = .707
CYCLES = 3
STARTS = np.asarray([0,630,1261,1780],dtype=int)
FPS = 60
TURN = 66                    # 1.1 seconds of video per true precession period
SWEEP = CYCLES*TURN
GAP = 84
END = len(STARTS)*SWEEP + (len(STARTS)-1)*GAP
HOLD = 72
W,H = 1200,694
BG = '#fcfcfa'
INK = '#182631'
LABEL = '#3c5260'
FAINT = '#b7c3c7'
LINE = '#849aa5'
GRID = '#d8e0e2'
TEAL = '#006b75'
LIGHT = '#c2dede'
RED = '#cb4924'
X,Y = 208.,238.
R = 140.
XL,XR = 472.,1142.
XB,XE,TOP,BOT = 100.,1142.,486.,615.
OMEGA = 2*math.pi*F
DURATION = CYCLES/F


def env(t):
    return np.exp(-t/TAU)


def voltage(t):
    return env(t)*np.cos(OMEGA*t)


def frame_data(i):
    """Three true periods in each view. Only integer cycles elapse between views.

    Between windows, advance the envelope on whole cycles at a fixed phase.
    This avoids a false low-frequency carrier in the accelerated intervals.
    """
    i = min(i,END)
    k,j = divmod(i,SWEEP+GAP)
    start = int(STARTS[k])
    if j<=SWEEP:
        age = j/(TURN*F)
        t = start/F+age
        return k,t,age,0.
    u = (j-SWEEP)/GAP
    steps = int(STARTS[k+1])-start-CYCLES
    q = (1-math.cos(math.pi*u))*.5
    t = (start+CYCLES+round(q*steps))/F
    return k,t,0.,u


def unit(angle):
    return np.stack([np.sin(angle),-np.cos(angle)],axis=-1)


def arrow_poly(start,end,width=5,head=16,spread=7):
    p,q=np.array(start),np.array(end)
    d=q-p
    d=d/np.linalg.norm(d)
    v=np.array([-d[1],d[0]])
    neck=q-d*head
    return np.array([p+v*width/2,neck+v*width/2,neck+v*spread,
                     q,neck-v*spread,neck-v*width/2,p-v*width/2])


def sweep_xy(age,t0):
    return XL+(XR-XL)*age/DURATION, Y-R*voltage(age+t0)


def decay_xy(t):
    return XB+(XE-XB)*t,BOT-(BOT-TOP)*env(t)


class Plate:
    def __init__(self,scale):
        self.scale=scale
        self.fig=Figure(figsize=(W/72,H/72),dpi=72*scale,facecolor=BG)
        self.canvas=FigureCanvasAgg(self.fig)
        self.ax=self.fig.add_axes([0,0,1,1])
        self.ax.set_xlim(0,W)
        self.ax.set_ylim(H,0)
        self.ax.set_axis_off()
        self.fixed=True
        self.paint_base()
        self.canvas.draw()
        self.static=self.canvas.copy_from_bbox(self.fig.bbox)
        self.fixed=False
        # One transparent transverse direction per representative spin packet.
        self.q=np.tan(math.pi*((np.arange(27)+.5)/27-.5))
        self.origin=np.array([X,Y])
        self.ts=np.linspace(0.,DURATION,901)
        self.previous=np.linspace(0.,1.,1051)
        self.number=[]
        for c in '0123456789.':
            t=self.label(0,0,c,23,INK,family='DejaVu Sans Mono',paint=False)
            self.number.append(t)

    def place(self,artist):
        if self.fixed:
            self.ax.add_artist(artist)
        else:
            artist.set_figure(self.fig)
            artist.set_transform(self.ax.transData)
            artist.draw(self.canvas.get_renderer())
        return artist

    def line(self,x,y,color,width=1,dashes=None,alpha=1.):
        a=Line2D(x,y,color=color,linewidth=width,alpha=alpha,solid_capstyle='round',
                 solid_joinstyle='round',dash_capstyle='butt')
        if dashes:
            a.set_dashes(dashes)
        return self.place(a)

    def dot(self,x,y,r,fc,ec='none',width=0,alpha=1):
        self.place(Circle((x,y),r,facecolor=fc,edgecolor=ec,linewidth=width,alpha=alpha))

    def label(self,x,y,s,size=22,c=INK,ha='center',family='DejaVu Sans',paint=True):
        z=mpl.text.Text(x=x,y=y,text=s,fontsize=size,color=c,ha=ha,va='center',fontfamily=family)
        if paint:
            return self.place(z)
        z.set_figure(self.fig)
        z.set_transform(self.ax.transData)
        return z

    def arrow(self,a,b,c,*shape):
        self.place(Polygon(arrow_poly(a,b,*shape),closed=True,facecolor=c,edgecolor='none'))

    def paint_base(self):
        # The viewer looks along the field axis. Both upper panels have unit scale R.
        self.label(X,42,r'$\odot\ \ B_0 = '+f'{FIELD/1000:.3f}'+r'\ \mathrm{\mu T}$',27)
        self.label(XL-22,42,r'$V/V_0$',27)
        self.label(XR,42,r'$f_{\mathrm{p}} = '+f'{F:,.2f}'.replace(',',r'\,')+r'\ \mathrm{Hz}$',27,INK,'right')
        self.dot(X,Y,R,'none',LINE,1.25)
        self.line([X-R-19,X+R+19],[Y,Y],FAINT,1.15)
        self.line([X,X],[Y-R-16,Y+R+16],FAINT,1.15)
        self.label(X+R+34,Y+18,r'$x$',23,LABEL)
        self.label(X-16,Y-R-18,r'$y$',23,LABEL)
        # Precession sense for a positive gyromagnetic ratio and B pointing out of the page.
        a=np.linspace(.57,1.08,65)
        seg=unit(a)*(R+18)+[X,Y]
        self.line(*seg[:-4].T,INK,1.7)
        self.arrow(seg[-12],seg[-1],INK,1.5,10,4.4)
        # Voltage, with a period dimension rather than a decorative grid.
        self.line([XL,XR],[Y,Y],LINE,1.05)
        for tick in (-1,-.5,0,.5,1):
            y=Y-tick*R
            self.line([XL-6,XL],[y,y],INK,1.35)
            if tick in [-1,0,1]:
                self.label(XL-15,y,('%g'%tick).replace('-','−'),20,LABEL,'right')
        self.line([XL,XL],[Y-R-7,Y+R+8],INK,1.2)
        self.line([XL,XR],[Y+R+9,Y+R+9],INK,1.2)
        for t in np.arange(0,1.601,.1):
            x=XL+(XR-XL)*t*.001/DURATION
            major=abs(t*2-round(t*2))<1e-5
            self.line([x,x],[Y+R+9,Y+R+(17 if major else 13)],INK,1.2)
            if major:
                self.label(x,Y+R+34,f'{t:.1f}' if t else '0',20,LABEL)
        self.label((XL+XR)/2,Y+R+68,r'$\Delta t\ \mathrm{(ms)}$',24)
        # The dimension rule spans the first peak-to-peak interval.
        x1,x2=XL,XL+(XR-XL)/CYCLES
        self.line([x1,x2],[75,75],LABEL,1.2)
        for x in (x1,x2):
            self.line([x,x],[68,86],LABEL,1.15)
        self.label((x1+x2)/2,51,f'${1e6/F:.2f}'+r'\ \mathrm{\mu s}$',22,LABEL)
        # One second of amplitude, shown at the same scale throughout.
        self.line([XB,XB],[TOP-1,BOT],INK,1.3)
        self.line([XB,XE],[BOT,BOT],INK,1.3)
        self.label(XB-14,TOP,'1',20,LABEL,'right')
        self.label(XB-14,BOT,'0',20,LABEL,'right')
        self.label(XB-56,TOP+44,r'$A/A_0$',22)
        for i in range(11):
            x=XB+(XE-XB)*i/10
            self.line([x,x],[BOT,BOT+(9 if i%2==0 else 5)],INK,1.2)
            if i%2==0:
                self.label(x,BOT+29,f'{100*i}',20,LABEL)
        self.label((XB+XE)/2,BOT+55,r'$t\ \mathrm{(ms)}$',23)
        x,y=decay_xy(TAU)
        self.line([XB,x],[y,y],LINE,1,(3.5,5))
        self.line([x,x],[y,BOT],LINE,1,(3.5,5))
        self.label(XB-16,y,r'$1/e$',21,LABEL,'right')
        self.label(x,TOP+8,r'$\tau = '+f'{TAU*1e3:.0f}'+r'\ \mathrm{ms}$',23,LABEL)
        self.line([x,x],[TOP+29,y-9],LINE,1,(3,4))
        ts=np.linspace(0,1,760)
        self.line(*decay_xy(ts),FAINT,2.1)
        self.label(1122,TOP+7,'ms',21,INK)
        self.label(985,TOP+7,r'$t\, =$',24,INK,'right')

    def draw(self,i):
        self.canvas.restore_region(self.static)
        k,t,age,transition=frame_data(i)
        a=OMEGA*age
        amp=env(t)
        p=self.origin+R*amp*unit(a)
        # Pencil-thin identical moments have a Lorentzian spread of frequencies.
        # The strong vector is their exact continuum mean, not a fit to the visible subset.
        dirs=unit(a+self.q*t/TAU)
        side=np.stack([-dirs[:,1],dirs[:,0]],axis=1)
        tip=self.origin+R*dirs
        neck=tip-10*dirs
        polygons=np.stack([self.origin+.67*side,neck+.67*side,neck+3.45*side,
                           tip,neck-3.45*side,neck-.67*side,self.origin-.67*side],1)
        self.place(PolyCollection(polygons,closed=True,edgecolors='none',facecolors='#7496a6',alpha=.67))
        # Frozen first window for amplitude comparison. Deliberately subdued.
        if k>0 or transition:
            self.line(*sweep_xy(self.ts,0),GRID,1.75,(4,4))
        if transition:
            # Advance in integral periods. The entire local view follows the falling envelope.
            self.line(*sweep_xy(self.ts,t),TEAL,3.1,alpha=1.-.77*transition**3)
        else:
            self.line(*sweep_xy(self.ts,STARTS[k]/F),LIGHT,2.1)
            u=self.ts[self.ts<age]
            x,y=sweep_xy(np.r_[u,age],STARTS[k]/F)
            self.line(x,y,TEAL,3.4)
            assert abs(y[-1]-p[1])<1.e-7
            # Leave the axis labels clear as the projection crosses them.
            for left,right in [(p[0],X+R+16),(XL+3,x[-1])]:
                if right>left:
                    self.line([left,right],[p[1],p[1]],RED,1.45,(4,5),alpha=.82)
            self.dot(x[-1],y[-1],6.7,RED,BG,1.8)
        self.arrow(self.origin,p,TEAL,5.7,min(19,amp*R*.45),8.7)
        self.dot(X,Y,5.1,INK,BG,1.3)
        # Time coordinate follows true elapsed time, including skipped cycles.
        tx,ty=decay_xy(t)
        self.line(*decay_xy(np.r_[self.previous[self.previous<t],t]),TEAL,3.4)
        for start in STARTS:
            xx,yy=decay_xy(start/F)
            self.dot(xx,yy,4.65,BG,TEAL if t>=start/F else LINE,1.6)
        self.line([tx,tx],[ty+2,BOT],RED,1.4)
        self.dot(tx,ty,6.9,RED,BG,1.5)
        for j,c in enumerate(f'{t*1000:6.2f}'):
            if c!=' ':
                digit=self.number[10 if c=='.' else int(c)]
                digit.set_position((1004+j*15,TOP+7))
                digit.draw(self.canvas.get_renderer())
        return np.asarray(self.canvas.buffer_rgba())


def proof(path):
    path.mkdir(parents=True,exist_ok=True)
    p=Plate(1)
    for n in (42,171,248,417,720,END):
        a=p.draw(n)
        mpl.image.imsave(path/f'proof-{n}.png',a)


def render(path):
    path.mkdir(exist_ok=True,parents=True)
    master = path/(NAME+'.mp4')
    with TemporaryDirectory() as work:
        work=Path(work)
        # Render at 2400 x 1388. Produce the full-rate HD file and browser loop from one pass.
        p=Plate(2)
        cmd=['ffmpeg','-loglevel','error','-nostdin','-y','-f','rawvideo','-pix_fmt','rgba',
             '-s',f'{2*W}x{2*H}','-r',str(FPS),'-i','pipe:0',
             '-filter_complex',f'[0:v]split=2[a][b];[a]tpad=stop_mode=clone:stop={HOLD},format=yuv420p[film];[b]select=not(mod(n\\,2)),setpts=N/(30*TB),scale={W}:{H}:flags=lanczos,format=rgb24[loop]',
             '-map','[film]','-c:v','libx264','-preset','fast','-crf','14','-movflags','+faststart',str(master),
             '-map','[loop]','-r','30','-compression_level','1','-start_number','0',str(work/'%04d.png')]
        with subprocess.Popen(cmd,stdin=subprocess.PIPE) as proc:
            for i in range(END+1):
                a=p.draw(i)
                proc.stdin.write(a.data)
                if i%120==0:
                    print('frame',i,flush=True)
                if i==END:
                    mpl.image.imsave(path/(NAME+'.png'),a)
            proc.stdin.close()
            if proc.wait():
                raise RuntimeError('ffmpeg failed')
        frames=sorted(work.glob('*.png'))
        assert len(frames)==END//2+1
        args=['img2webp','-loop','0','-lossy','-q','91','-m','4']
        for i,f in enumerate(frames):
            delay=round((i+1)*1000/30)-round(i*1000/30)
            if i==len(frames)-1:
                delay=round((END+HOLD+1)*1000/FPS)-round(i*1000/30)
            args.extend(['-d',str(delay),str(f)])
        subprocess.run(args+['-o',str(path/(NAME+'.webp'))],check=True)


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--proof',type=Path)
    parser.add_argument('--out',type=Path,default=BASE/'docs/assets')
    cfg=parser.parse_args()
    if cfg.proof:
        proof(cfg.proof)
    else:
        render(cfg.out)
