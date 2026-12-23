"""Data-only graphics. All labels, interpretation and source notes live in Markdown."""
import csv
import numpy as np
from PIL import Image, ImageDraw
from maps import ROOT, OUT, BG, IVORY, ICE, GOLD, PIVOT

GRID = (36, 52, 83)
DIM = (109, 131, 164)
PEACH = (251, 157, 110)
S = 2

def save_loop(frames, durations, base):
    frames[-1].save(OUT/(base+'.png'), optimize=True)
    # One palette for the whole sequence prevents colour flicker on stationary terrain.
    atlas = Image.new('RGB',(frames[0].width,frames[0].height*3))
    for i,f in enumerate([frames[0],frames[len(frames)//2],frames[-1]]):
        atlas.paste(f,(0,i*f.height))
    palette = atlas.quantize(colors=250, method=Image.Quantize.MEDIANCUT)
    seq = [im.quantize(palette=palette,dither=Image.Dither.NONE) for im in frames]
    seq[0].save(OUT/(base+'.gif'),save_all=True,append_images=seq[1:],duration=durations,
                loop=0,optimize=False,disposal=1)

def dot(d,x,y,r,fill,outline=None,width=1):
    d.ellipse((x-r,y-r,x+r,y+r),fill,outline,width)

def animate_search(data):
    top, width, pad = 24, 505, 24
    W,H = 1280,553
    left = (pad,W-pad-width)
    canvas = Image.new("RGB",(W*S,H*S),BG)
    d = ImageDraw.Draw(canvas)
    for x0,(_,v,_) in zip(left,data):
        # Each background gets its own contrast stretch. No inference uses these display values.
        a = (v-np.median(v))/np.std(v)
        val = np.clip(.47 + .22*a,0,1)
        rgb = np.dstack([np.interp(val,[0,.55,1],c) for c in [(9,20,77),(18,43,98),(43,83,140)]])
        arr = Image.fromarray(rgb.astype('uint8')).resize((width*S,width*S),Image.Resampling.LANCZOS)
        canvas.paste(arr,(x0*S,top*S))
        for i in range(0,101,20):
            u = (i+.5)*width/101
            for side in [-1,1]:
                for axis in [0,1]:
                    p = lambda z: ((x0+(u if axis else z))*S,(top+(z if axis else u))*S)
                    edge = 0 if side<0 else width
                    d.line([p(edge),p(edge+side*6)],DIM,S)
    path = data[0][0]
    xy = [(W*S/2+u*.14*S,H*S/2-v*.14*S) for u,v in path]
    d.line(xy, GRID, 2*S)
    for x,y in xy:
        dot(d,x,y,4*S,DIM)
    frames, times = [],[]
    for n in range(1,26):
        im=canvas.copy()
        d=ImageDraw.Draw(im)
        for x0,(_,_,masks) in zip(left,data):
            mask = masks[n-1]
            yy,xx=np.where(mask)
            r=2 if len(xx)>300 else 4
            if len(xx)<=30:
                for i,j in zip(xx.tolist(),yy.tolist()):
                    dot(d,(x0+5*i)*S+5,(top+5*j)*S+5,11,(150,104,51))
            for i,j in zip(xx.tolist(),yy.tolist()):
                dot(d,(x0+5*i)*S+5,(top+5*j)*S+5,r,GOLD)
            a=(x0+width/2+PIVOT[0]/40)*S
            b=(top+width/2-PIVOT[1]/40)*S
            for dr in (-1,1):
                for length,color in [(S*4,BG),(S*2,ICE)]:
                    d.line([(a+dr*14*S,b),(a+dr*21*S,b)],color,length)
                    d.line([(a,b+dr*14*S),(a,b+dr*21*S)],color,length)
            dot(d,a,b,12*S,None,ICE,2*S)
        if n>1:
            d.line(xy[:n],ICE,3*S)
        for x,y in xy[:n]:
            dot(d,x,y,4*S,IVORY)
        x,y = xy[n-1]
        dot(d,x,y,10*S,BG,ICE,2*S)
        dot(d,x,y,5*S,IVORY)
        frames.append(im.resize((W,H),Image.Resampling.LANCZOS))
        times.append({1:800,20:1000,21:1300,25:3000}.get(n,240))
    save_loop(frames,times,'rf-search')

def traces():
    with (ROOT/'docs/evidence/flight-tl-traces.csv').open() as f:
        rows = list(csv.DictReader(f))
    with (ROOT/'docs/evidence/flight47-heldout-metrics.csv').open() as f:
        reference=list(csv.DictReader(f))
    canvas=Image.new("RGB",(1280*S,344*S),BG)
    d=ImageDraw.Draw(canvas)
    lines=[]
    for start,expected in zip([42,392],reference,strict=True):
        r = [a for a in rows if a['flight']==expected['flight']]
        t = np.array([float(a['t']) for a in r])
        np.testing.assert_allclose(np.diff(t),.05)
        np.testing.assert_allclose(len(t)/20,float(expected['duration_s']))
        x = (start+15.4*(t-t[0]))*S
        for v in np.arange(41900,42251,50):
            y = (172-(v-42075)*.8)*S
            d.line([(x[0],y),(x[-1],y)],GRID,S)
        for u in np.arange(0,len(t)/20,5):
            k=(start+u*15.4)*S
            d.line([(k,32*S),(k,312*S)],GRID,S)
        for col,c,q in [('ellipsoid38',PEACH,'baseline_sd_nt'),('residual_TL_static47',ICE,'fitted_sd_nt')]:
            a=np.array([float(v[col]) for v in r])
            np.testing.assert_allclose(a.std(ddof=1),float(expected[q]),atol=.00001)
            assert a.min()>41900 and a.max()<42250
            lines.append((list(zip(x,(172-(a-42075)*.8)*S)),c))
    frames=[]
    for frac in np.linspace(0,1,91):
        im = canvas.copy()
        d=ImageDraw.Draw(im)
        for trace,c in lines:
            k=min(len(trace),1+round(frac*(len(lines[-1][0])-1)))
            if k>1:
                d.line(trace[:k],c,3 if c==PEACH else 4,joint='curve')
            if k<len(trace):
                dot(d,*trace[k-1],5*S,IVORY,c,S)
        frames.append(im.resize((1280,344),Image.Resampling.LANCZOS))
    save_loop(frames, [100]+[60]*89+[3000],'rf-transfer')

if __name__=='__main__':
    traces()
