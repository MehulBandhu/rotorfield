"""Exact, programmatic graphics. No model-based imagery or captions."""
from pathlib import Path
from functools import lru_cache
from PIL import Image,ImageDraw,ImageFont
import numpy as np,pandas as pd,subprocess,sys
from scipy.ndimage import map_coordinates
R=Path(__file__).parent/'results'
OUT=R.parents[2]/'docs/assets'
B='#0568bd';O='#cd5610';K='#152331';M='#596470';L='#dbe1e7';W='#ffffff'
fontroot=Path('/System/Library/Fonts/Supplemental')
@lru_cache(maxsize=60)
def font(sz,bold):
    return ImageFont.truetype(str(fontroot/('Arial Bold.ttf' if bold else 'Arial.ttf')),sz)
class Canvas:
    def __init__(self,w,h,s):
        self.im=Image.new('RGB',(round(w*s),round(h*s)),W)
        self.d=ImageDraw.Draw(self.im);self.s=s
    def p(self,*xy):return tuple(round(x*self.s) for x in xy)
    def txt(self,x,y,s,sz=25,col=K,a='lm',bold=False):
        self.d.text(self.p(x,y),str(s),font=font(round(sz*self.s),bold),fill=col,anchor=a)
    def line(self,pts,c=K,w=2):
        self.d.line([self.p(*p) for p in pts],fill=c,width=round(w*self.s),joint='curve')
    def dot(self,x,y,r,c,stroke=None,sw=1):
        self.d.ellipse(self.p(x-r,y-r,x+r,y+r),fill=c,outline=stroke,width=round(sw*self.s))
    def dash(self,x1,x2,y,c,wd=2,span=14):
        for x in np.arange(x1,x2,span*1.65):
            self.line([(x,y),(min(x2,x+span),y)],c,wd)
    def mark(self,x,y,c,t,r=7):
        if t==0:self.dot(x,y,r,c,W,1.2)
        else:self.d.polygon([self.p(x,y-r*1.3),self.p(x+r*1.3,y),self.p(x,y+r*1.3),self.p(x-r*1.3,y)],fill=c,outline=W,width=round(self.s))
def sweeps():
    a=pd.read_csv(R/'test.csv')
    a=a[(a.speed==15)&(a['case']=='base')&(a.method=='Plan')]
    groups=pd.read_csv(R/'routes.csv').query('test==1').cluster.values
    rng=np.random.default_rng(20261222)
    idx=[np.flatnonzero(np.repeat(groups,5)==g) for g in np.unique(groups)]
    ids=[np.concatenate([idx[i] for i in rng.integers(len(idx),size=len(idx))]) for _ in range(2000)]
    names=['none','Lite']+[f'{hz}Hz-{s}' for hz in [1,5] for s in [5,10,25,50]]
    vals=a.pivot(index=['route','draw'],columns='sensor',values='end')[names].values
    b=np.stack([np.percentile(vals[j],[50,95],axis=0) for j in ids])
    lo,hi=np.percentile(b,[2.5,97.5],axis=0); dat=np.percentile(vals,[50,95],axis=0)
    pd.DataFrame([[nm,stat,dat[i,j],lo[i,j],hi[i,j]] for i,stat in enumerate([50,95]) for j,nm in enumerate(names)],columns=['sensor','percentile','error_m','lo','hi']).to_csv(R/'sweep.csv',index=False)
    a=Canvas(1600,705,2)
    for p,(s,c) in enumerate([('1 Hz',O),('5 Hz',B)]):
        x=75+p*195;a.line([(x,53),(x+69,53)],c,3);a.mark(x+35,53,c,p,8);a.txt(x+85,53,s,27,c,bold=True)
    for x,s,c in [(495,'PPM-Lite',K),(785,'Plan',M)]:
        a.dash(x,x+80,53,c,2.6,13 if c==K else 5);a.txt(x+96,53,s,26,c)
    a.txt(1537,53,'10 km     ·     n = 500',25,M,'rm')
    for j,(ymax,dy) in enumerate([(210,50),(550,100)]):
        left=98+j*790;right=left+638;top=165;bottom=563
        def X(q):return left+(right-left)*(q-1)/53.
        def Y(q):return bottom-(bottom-top)*q/ymax
        a.txt(left,121,'P50   (m)' if not j else 'P95   (m)',29,K,bold=True)
        for tick in np.arange(0,ymax+1,dy):
            y=Y(tick)
            a.line([(left,y),(right,y)],L if tick else M,1.4);a.txt(left-17,y,int(tick),23,M,'rm')
        for q in [5,10,25,50]:
            a.txt(X(q),bottom+31,q,23,M,'mm')
        a.txt((left+right)/2,bottom+85,'σ  (nT)',27,K,'mm')
        for ii,col in [(0,M),(1,K)]:
            a.dash(left,right,Y(dat[j,ii]),col,2,6 if ii==0 else 13)
        for i,col in enumerate((O,B)):
            points=[]
            for k,q in enumerate((5,10,25,50)):
                h=2+4*i+k;x=X(q);y=Y(dat[j,h])
                points.append((x,y))
                # displaced whiskers keep the tested coordinates on the true scale
                xx=x+(-8 if i==0 else 8)
                l=Y(lo[j,h]);u=Y(hi[j,h]);cc=('#e6a77c','#82b7e0')[i]
                a.line([(xx,u),(xx,l)],cc,2)
                for yy in (l,u):a.line([(xx-4,yy),(xx+4,yy)],cc,2)
            a.line(points,col,3.5)
            for x,y in points:a.mark(x,y,col,i,7)
    a.im.save(OUT/'ppm-rate.png');a.im.resize((1100,485),Image.Resampling.LANCZOS).save(R/'sweep-preview.png')
    print('CI max',hi.max())
if __name__=='__main__':sweeps()
