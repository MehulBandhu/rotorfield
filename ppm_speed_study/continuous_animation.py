"""Presentation replay of original trial 0: old fixed path versus new continuous state."""
import os
os.environ.setdefault('OPENBLAS_NUM_THREADS','1')
from pathlib import Path
import subprocess,json
import numpy as np
import pandas as pd
from PIL import Image,ImageDraw,ImageFont
from scipy.ndimage import map_coordinates
import stress as q
P=Path(__file__).resolve().parent;R=P/'realistic_navigation';OUT=R/'presentation';OUT.mkdir(exist_ok=True)
W,H=1920,1080;FPS=24;N=768;BG=(11,18,28);CARD=(18,29,42);WHITE=(239,244,247);MUTED=(151,170,187);GRAY=(128,143,157);COLORS=[(244,178,77),(61,210,213)]
fonts=Path('/System/Library/Fonts/Supplemental')
def font(n,b=False):return ImageFont.truetype(str(fonts/('Arial Bold.ttf' if b else 'Arial.ttf')),n)
d=q.load_data();ss,x,y=d['paths'][0];x0,y0=x[0],y[0];_,tg,dr,*_=q.common(d,0,25.,'moving',0);dx,dy=dr[1]
a=[dict(np.load(P/f'visual_audit/replays/t000_c{ci}_g1.npz')) for ci in [0,2]];f=[pd.read_csv(R/'results'/f'paired_c{ci}_n65536.csv') for ci in [0,2]]
ymin=min(v['oy'].min()+v['py'].min() for v in a)-.8;ymax=max(v['oy'].max()+v['py'].max() for v in a)+.8;mw,mh=856,622;span=(ymax-ymin)*mw/mh;xc=(min(v['ox'].min()+v['px'].min() for v in a)+max(v['ox'].max()+v['px'].max() for v in a))/2;bounds=(xc-span/2,xc+span/2,ymin,ymax)
lo,hi=np.percentile(d['z'][np.isfinite(d['z'])],[2,98])
def background(b,size):
 x1,x2,y1,y2=b;ww,hh=size;xx=np.linspace(x1,x2,ww)/.0375;yy=np.linspace(y2,y1,hh)/.0375;z=map_coordinates(d['z'],[np.broadcast_to(yy[:,None],(hh,ww)),np.broadcast_to(xx[None,:],(hh,ww))],order=1,mode='constant',cval=np.nan);v=np.nan_to_num(np.clip((z-lo)/(hi-lo),0,1),nan=.18);return Image.fromarray(np.stack([26+74*v,41+85*v,55+91*v],axis=-1).astype('uint8'))
base=background(bounds,(mw,mh))
def pos(xx,yy,b,size):return ((xx-b[0])/(b[1]-b[0])*size[0],(b[3]-yy)/(b[3]-b[2])*size[1])
def dot(g,p,col,r=6):
 xx,yy=p;g.ellipse((xx-r-3,yy-r-3,xx+r+3,yy+r+3),fill=BG);g.ellipse((xx-r,yy-r,xx+r,yy+r),fill=col)
def aided(t):
 j=max(0,int(np.searchsorted(tg,t,side='right')-1));prev=max(0,j-1);dt=max(tg[j]-tg[prev],1e-9);return np.array([dx[j]+(t-tg[j])*(dx[j]-dx[prev])/dt,dy[j]+(t-tg[j])*(dy[j]-dy[prev])/dt])
def panel(ci,t):
 data=f[ci];j=max(0,int(np.searchsorted(data.time_s,t,side='right')-1));r=data.iloc[j];truth=np.array([np.interp(t*.025,ss,x),np.interp(t*.025,ss,y)])
 ds=aided(t)-aided(r.time_s);b=r.heading_rad;scale=1+r.scale;new=np.array([r.x_km,r.y_km])+np.array([ds[0]*np.cos(b)-ds[1]*np.sin(b),ds[0]*np.sin(b)+ds[1]*np.cos(b)])/scale
 aa=a[ci];k=int(aa['frame_idx'][min(40,int(t//10))]);wi=int(np.flatnonzero(aa['snapshot_idx']==k)[0]);best=aa['weights'][wi].argmax();old=np.array([x0,y0])+aided(t)+[aa['ox'][best],aa['oy'][best]]
 im=base.copy();g=ImageDraw.Draw(im);done=ss<=t*.025;pts=[pos(xx,yy,bounds,im.size) for xx,yy in zip(x[done][::8],y[done][::8])];pts.append(pos(*truth,bounds,im.size))
 if len(pts)>1:g.line(pts,fill=WHITE,width=3)
 dot(g,pos(*truth,bounds,im.size),WHITE)
 if r.used>0:
  dot(g,pos(*old,bounds,im.size),GRAY);dot(g,pos(*new,bounds,im.size),COLORS[ci]);ib=(truth[0]-.8,truth[0]+.8,truth[1]-.8,truth[1]+.8);ins=background(ib,(232,232));ig=ImageDraw.Draw(ins);p=pos(*new,ib,ins.size);rad=r.r95_m/1000/1.6*232
  if np.isfinite(rad) and rad<500:ig.ellipse((p[0]-rad,p[1]-rad,p[0]+rad,p[1]+rad),outline=COLORS[ci],width=2)
  dot(ig,pos(*old,ib,ins.size),GRAY,5);dot(ig,(116,116),WHITE,5);dot(ig,p,COLORS[ci],5);im.paste(ins,(mw-252,mh-252));g=ImageDraw.Draw(im);g.rectangle((mw-253,mh-253,mw-20,mh-20),outline=(43,60,77),width=2);g.rounded_rectangle((mw-252,mh-281,mw-20,mh-253),radius=4,fill=BG);g.text((mw-242,mh-277),'CLOSE-UP  /  1.6 km',font=font(16),fill=MUTED)
 g.text((22,19),'N ↑',font=font(20),fill=WHITE);bar=5/(bounds[1]-bounds[0])*mw;g.line((22,mh-31,22+bar,mh-31),fill=MUTED,width=3);g.text((22,mh-61),'5 km',font=font(18),fill=MUTED)
 return im,int(r.used),np.linalg.norm(old-truth)*1000,np.linalg.norm(new-truth)*1000
proc=subprocess.Popen(['/opt/homebrew/bin/ffmpeg','-y','-loglevel','error','-f','rawvideo','-vcodec','rawvideo','-pix_fmt','rgb24','-s',f'{W}x{H}','-r',str(FPS),'-i','-','-an','-c:v','libx264','-preset','fast','-crf','18','-pix_fmt','yuv420p','-movflags','+faststart',str(OUT/'continuous_navigation.mp4')],stdin=subprocess.PIPE)
for i in range(N):
 t=float(np.clip((i/FPS-2)/26,0,1)*400);im=Image.new('RGB',(W,H),BG);g=ImageDraw.Draw(im);g.text((60,38),'Magnetic navigation',font=font(48,True),fill=WHITE);g.text((62,102),'Continuous position correction',font=font(24),fill=MUTED);g.text((1420,48),'10 km  ·  25 m/s',font=font(26,True),fill=WHITE);g.text((1420,90),'SIMULATION  /  GSI MAGNETIC MAP',font=font(18),fill=MUTED)
 for ci,name in enumerate(['PPM-Lite','Toroid 1 Hz']):
  left=60+920*ci;g.rounded_rectangle((left,152,left+880,926),radius=16,fill=CARD);g.ellipse((left+24,177,left+35,188),fill=COLORS[ci]);g.text((left+48,168),name,font=font(26,True),fill=WHITE);pic,used,olderr,newerr=panel(ci,t);im.paste(pic,(left+12,290));g=ImageDraw.Draw(im)
  for off,label,val in [(24,'Readings used',str(used)),(280,'Fixed-path error','—' if used==0 else f'{olderr:,.0f} m'),(552,'Continuous error','—' if used==0 else f'{newerr:,.0f} m')]:g.text((left+off,215),label,font=font(18),fill=MUTED);g.text((left+off,241),val,font=font(32,True),fill=WHITE)
 g.ellipse((62,948,74,960),fill=WHITE);g.text((85,942),'Aircraft',font=font(20),fill=WHITE);g.ellipse((230,948,242,960),fill=GRAY);g.text((253,942),'Fixed path',font=font(20),fill=MUTED);g.ellipse((425,948,437,960),fill=COLORS[0]);g.ellipse((442,948,454,960),fill=COLORS[1]);g.text((465,942),'Continuous',font=font(20),fill=WHITE);g.text((950,942),'Circle: reported 95% position radius',font=font(18),fill=MUTED)
 g.line((62,997,1858,997),fill=(43,60,77),width=5);g.line((62,997,62+1796*t/400,997),fill=WHITE,width=5);g.text((62,1015),f'{t:05.1f} s  /  400 s',font=font(20),fill=WHITE);g.text((415,1015),f'{t*.025:.2f} km  /  10 km',font=font(20),fill=WHITE);g.text((950,1015),'Same flight and start prior  ·  65,536 particles',font=font(18),fill=MUTED)
 if i in [0,204,360,672,767]:im.save(OUT/f'preview_{i:03d}.png')
 proc.stdin.write(im.tobytes())
proc.stdin.close();assert proc.wait()==0
(OUT/'README.txt').write_text('Original preselected trial 0, same observations and regional starting prior. New method uses 65,536 particles fixed before evaluation; other counts are reported in the study. Current poses are propagated using available past aiding, without interpolation toward future magnetic updates. Circle is radial 95% mass around the posterior mean, not a Gaussian ellipse or proof of accuracy. Numerical convergence and uncertainty calibration remain evaluation criteria.\n');print('Updated presentation replay complete')
