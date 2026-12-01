"""Presentation video from the verified first-trial posterior replay; no new simulation."""
import os
os.environ.setdefault('OPENBLAS_NUM_THREADS','1')
from pathlib import Path
import numpy as np
from PIL import Image,ImageDraw,ImageFont,ImageFilter
from scipy.ndimage import map_coordinates
import subprocess,json,csv,hashlib
import stress as q
P=Path(__file__).resolve().parent;R=P/'visual_audit';OUT=R/'presentation';OUT.mkdir(exist_ok=True)
W,H=1920,1080;FPS=24;DURATION=32;N=FPS*DURATION
BG=(11,18,28);CARD=(18,29,42);WHITE=(239,244,247);MUTED=(151,170,187);LINE=(43,60,77)
COLORS=[(244,178,77),(61,210,213)]
fontroot=Path('/System/Library/Fonts/Supplemental')
def font(n,bold=False):return ImageFont.truetype(str(fontroot/('Arial Bold.ttf' if bold else 'Arial.ttf')),n)
F={n:font(n) for n in [16,18,20,22,24,26,30,32,40,48,54]};FB={n:font(n,True) for n in [20,22,24,26,30,32,40,48,54]}
d=q.load_data();ss,xx,yy=d['paths'][0];x0,y0=xx[0],yy[0]
sch,tg,dr,*_=q.common(d,0,25.,'moving',0);dx,dy=dr[1]
A=[dict(np.load(R/f'replays/t000_c{ci}_g1.npz')) for ci in [0,2]]
# Fixed geographic extent shared by both instruments; square map cells remain square.
ymin=min(a['oy'].min()+a['py'].min() for a in A)-.8;ymax=max(a['oy'].max()+a['py'].max() for a in A)+.8
mh,mw=622,856;span=(ymax-ymin)*mw/mh
xc=(min(a['ox'].min()+a['px'].min() for a in A)+max(a['ox'].max()+a['px'].max() for a in A))/2
bounds=(xc-span/2,xc+span/2,ymin,ymax)
valid=d['z'][np.isfinite(d['z'])];vmin,vmax=np.percentile(valid,[2,98])
def base_map(bounds,size):
 x1,x2,y1,y2=bounds;w,h=size
 xs=np.linspace(x1,x2,w)/.0375;ys=np.linspace(y2,y1,h)/.0375
 z=map_coordinates(d['z'],[np.broadcast_to(ys[:,None],(h,w)),np.broadcast_to(xs[None,:],(h,w))],order=1,mode='constant',cval=np.nan)
 t=np.clip((z-vmin)/(vmax-vmin),0,1);t=np.nan_to_num(t,nan=.18)
 rgb=np.stack([26+74*t,41+85*t,55+91*t],axis=-1).astype('uint8');return Image.fromarray(rgb,'RGB').convert('RGBA')
base=base_map(bounds,(mw,mh));base.save(OUT/'map_background.png')
def xy(x,y,b,size):
 x1,x2,y1,y2=b;w,h=size;return ((x-x1)/(x2-x1)*w,(y2-y)/(y2-y1)*h)
def weights_at(a,t):
 fi=min(int(t//10),40);k=int(a['frame_idx'][fi]);j=int(np.where(a['snapshot_idx']==k)[0][0]);w=a['weights'][j].astype(float);w/=w.sum();return k,w

def overlay(im,b,w,a,px,py,color):
 # Project probability cells onto the native map; no smoothing of posterior probabilities.
 size=im.size;ww,hh=size;x1,x2,y1,y2=b
 xs=np.linspace(x1,x2,ww);ys=np.linspace(y2,y1,hh)
 ix=np.rint((xs-px-a['ox'].min())/.05).astype(int);iy=np.rint((ys-py-a['oy'].min())/.05).astype(int)
 ok=(iy[:,None]>=0)&(iy[:,None]<401)&(ix[None,:]>=0)&(ix[None,:]<401)
 matrix=w.reshape(401,401);density=matrix[np.clip(iy[:,None],0,400),np.clip(ix[None,:],0,400)]*len(w)
 alpha=np.where(ok,np.clip((np.log10(np.maximum(density,1e-20))+.4)/3.5,0,.85)*220,0).astype('uint8')
 layer=np.zeros((hh,ww,4),dtype='uint8');layer[:,:,:3]=color;layer[:,:,3]=alpha
 im.alpha_composite(Image.fromarray(layer));return im

def marker(draw,p,c,r=6,outline=True):
 x,y=p
 if outline:draw.ellipse((x-r-3,y-r-3,x+r+3,y+r+3),fill=BG)
 draw.ellipse((x-r,y-r,x+r,y+r),fill=c)

def panel(ci,t):
 a=A[ci];color=COLORS[ci];k,w=weights_at(a,t);n=int(a['valid'][:k+1].sum())
 px=x0+np.interp(t,tg,dx);py=y0+np.interp(t,tg,dy)
 tx=np.interp(t*.025,ss,xx);ty=np.interp(t*.025,ss,yy)
 best=int(w.argmax());bx=px+a['ox'][best];by=py+a['oy'][best]
 err=float(np.hypot(bx-tx,by-ty)*1000);mass=float(w[(a['ox']-a['ox'][best])**2+(a['oy']-a['oy'][best])**2<=.2**2].sum())
 im=base.copy()
 if n:overlay(im,bounds,w,a,px,py,color)
 draw=ImageDraw.Draw(im);b=bounds;size=(mw,mh)
 # Only the already travelled flight path is shown.
 ids=ss<=t*.025
 pts=[xy(x,y,b,size) for x,y in zip(xx[ids][::8],yy[ids][::8])];pts.append(xy(tx,ty,b,size))
 if len(pts)>1:draw.line(pts,fill=WHITE,width=3)
 marker(draw,xy(tx,ty,b,size),WHITE,6)
 if n:
  marker(draw,xy(bx,by,b,size),color,6)
  # Close-up follows the aircraft, so the white position dot stays centered.
  ib=(tx-.8,tx+.8,ty-.8,ty+.8);ins=base_map(ib,(232,232));overlay(ins,ib,w,a,px,py,color);di=ImageDraw.Draw(ins)
  p=xy(bx,by,ib,ins.size);r=.2/1.6*232
  if -r<p[0]<232+r and -r<p[1]<232+r:di.ellipse((p[0]-r,p[1]-r,p[0]+r,p[1]+r),outline=color,width=2)
  marker(di,(116,116),WHITE,5);marker(di,p,color,5)
  im.paste(ins,(mw-252,mh-252));draw=ImageDraw.Draw(im);draw.rectangle((mw-253,mh-253,mw-20,mh-20),outline=LINE,width=2)
  draw.rounded_rectangle((mw-252,mh-281,mw-20,mh-253),radius=4,fill=BG)
  draw.text((mw-242,mh-277),'CLOSE-UP  /  1.6 km',font=F[16],fill=MUTED)
 # Scale bar and north arrow are fixed, independent of the camera inset.
 bar=5/(b[1]-b[0])*mw;draw.line((22,mh-31,22+bar,mh-31),fill=MUTED,width=3);draw.text((22,mh-61),'5 km',font=F[18],fill=MUTED)
 draw.text((22,19),'N ↑',font=F[20],fill=WHITE)
 return im.convert('RGB'),dict(readings=n,error_m=err if n else None,model_confidence=mass if n else None,clock=t,posterior_epoch=k)

# The video holds the uniform prior briefly, then plays 400 s of flight over 26 s and holds the final result.
def clock(frame):return float(np.clip((frame/FPS-2)/26,0,1)*400)
records=[]
ff=['/opt/homebrew/bin/ffmpeg','-y','-loglevel','error','-f','rawvideo','-vcodec','rawvideo','-pix_fmt','rgb24','-s',f'{W}x{H}','-r',str(FPS),'-i','-','-an','-c:v','libx264','-preset','fast','-crf','18','-pix_fmt','yuv420p','-movflags','+faststart',str(OUT/'magnetic_navigation.mp4')]
proc=subprocess.Popen(ff,stdin=subprocess.PIPE)
for i in range(N):
 t=clock(i);im=Image.new('RGB',(W,H),BG);g=ImageDraw.Draw(im)
 g.text((60,38),'Magnetic navigation',font=FB[48],fill=WHITE)
 g.text((62,102),'PPM-Lite  /  Toroid 1 Hz',font=F[24],fill=MUTED)
 g.text((1420,48),'10 km  ·  25 m/s',font=FB[26],fill=WHITE)
 g.text((1420,90),'SIMULATION  /  GSI MAGNETIC MAP',font=F[18],fill=MUTED)
 for c,name in enumerate(['PPM-Lite','Toroid 1 Hz']):
  left=60+c*920;g.rounded_rectangle((left,152,left+880,926),radius=16,fill=CARD)
  g.ellipse((left+24,177,left+35,188),fill=COLORS[c]);g.text((left+48,168),name,font=FB[26],fill=WHITE)
  pic,s=panel(c,t);im.paste(pic,(left+12,290));g=ImageDraw.Draw(im)
  for off,label,value in [(24,'Readings used',str(s['readings'])),(280,'Position error','—' if s['error_m'] is None else f"{s['error_m']:,.0f} m"),(552,'Model confidence','—' if s['model_confidence'] is None else ('>99.9%' if s['model_confidence']>.999 else f"{s['model_confidence']:.1%}"))]:
   g.text((left+off,215),label,font=F[18],fill=MUTED);g.text((left+off,241),value,font=FB[32],fill=WHITE)
  if i in [0,48,204,360,516,672,767]:records.append(dict(frame=i,case=name,**s))
 # One legend, simple progress and precise qualification.
 g.ellipse((62,948,74,960),fill=WHITE);g.text((85,942),'Aircraft position',font=F[20],fill=WHITE)
 g.ellipse((302,948,314,960),fill=COLORS[0]);g.ellipse((319,948,331,960),fill=COLORS[1]);g.text((343,942),'Magnetic estimate',font=F[20],fill=WHITE)
 g.text((950,942),'Circle: 200 m from estimate',font=F[18],fill=MUTED)
 g.line((62,997,1858,997),fill=LINE,width=5);g.line((62,997,62+1796*t/400,997),fill=WHITE,width=5)
 g.text((62,1015),f'{t:05.1f} s  /  400 s',font=F[20],fill=WHITE)
 g.text((415,1015),f'{t*.025:.2f} km  /  10 km',font=F[20],fill=WHITE)
 g.text((950,1015),'20 × 20 km search  ·  First trial  ·  10 s updates',font=F[18],fill=MUTED)
 if i in [0,204,360,516,672,767]:im.save(OUT/f'preview_{i:03d}.png')
 proc.stdin.write(im.tobytes())
 if i%192==0:print(f'{i}/{N} frames',flush=True)
proc.stdin.close();assert proc.wait()==0
with (OUT/'keyframe_metrics.csv').open('w') as f:
 writer=csv.DictWriter(f,fieldnames=records[0].keys());writer.writeheader();writer.writerows(records)
assert all(abs(r['error_m']-296.939321005)<1e-4 for r in records if r['frame']==767)
meta={'duration_s':DURATION,'fps':FPS,'resolution':[W,H],'trial':0,'aiding':'set2','speed_m_s':25,'posterior_source':'verified original 50 m acquisition grids, sampled every 10 s','interpolation':'Flight position and dead reckoning move continuously; posterior weights are held between recorded snapshots.','selection':'Same first trial as the visual audit; no replacement based on outcome.','final_error_m':296.939321005,'platform_interference':'excluded','covariance_preprocessing':'Original offline full-corridor map-texture preprocessing retained.','source_sha256':{str(R/f'replays/t000_c{ci}_g1.npz'):hashlib.sha256((R/f'replays/t000_c{ci}_g1.npz').read_bytes()).hexdigest() for ci in [0,2]}}
(OUT/'provenance.json').write_text(json.dumps(meta,indent=2));print('Video complete',flush=True)
