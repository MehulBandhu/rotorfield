"""Field-use replay with an ensemble results card; fixed example ID, no outcome selection."""
import os
os.environ.setdefault('OPENBLAS_NUM_THREADS','1')
from pathlib import Path
from functools import lru_cache
import subprocess
import numpy as np
import pandas as pd
from PIL import Image,ImageDraw,ImageFont
from scipy.ndimage import map_coordinates
import field_operation as f
R=f.R;O=R/'presentation';O.mkdir(exist_ok=True);W,H=1920,1080;FPS=24;BG=(11,18,28);CARD=(18,29,42);WHITE=(239,244,247);MUTED=(151,170,187);C=[(244,178,77),(61,210,213)];FONT=Path('/System/Library/Fonts/Supplemental')
@lru_cache(None)
def font(n,b=False):return ImageFont.truetype(str(FONT/('Arial Bold.ttf' if b else 'Arial.ttf')),n)
d=f.load();ctx=f.scenario(d,1000,25.,'reference');data=[pd.read_csv(R/'results'/f'trace_1000_25_reference_{ci}_n4096.csv') for ci in [0,2]];summary=pd.read_csv(R/'results/summary.csv');allrows=pd.read_csv(R/'results/all_missions.csv');endtime=max(x.time_s.max() for x in data)
plan=np.vstack([ctx['out'],ctx['back'][1:]]);points=np.vstack([plan]+[a[['true_x_km','true_y_km']].to_numpy() for a in data]+[a[['est_x_km','est_y_km']].to_numpy() for a in data]);center=(points.min(axis=0)+points.max(axis=0))/2;yrange=max(7.,np.ptp(points[:,1])+1.7);mw,mh=856,622;xrange=yrange*mw/mh
if np.ptp(points[:,0])+1.7>xrange:xrange=np.ptp(points[:,0])+1.7;yrange=xrange*mh/mw
bounds=(center[0]-xrange/2,center[0]+xrange/2,center[1]-yrange/2,center[1]+yrange/2);lo,hi=np.percentile(d['z'][np.isfinite(d['z'])],[2,98])
def background(b,size):
 x1,x2,y1,y2=b;ww,hh=size;xx=np.linspace(x1,x2,ww)/.0375;yy=np.linspace(y2,y1,hh)/.0375;z=map_coordinates(d['z20'],[np.broadcast_to(yy[:,None],(hh,ww)),np.broadcast_to(xx[None,:],(hh,ww))],order=1,mode='constant',cval=np.nan);v=np.nan_to_num(np.clip((z-lo)/(hi-lo),0,1),nan=.18);return Image.fromarray(np.stack([26+74*v,41+85*v,55+91*v],axis=-1).astype('uint8'))
def xy(x,y,b,size):return ((x-b[0])/(b[1]-b[0])*size[0],(b[3]-y)/(b[3]-b[2])*size[1])
def dot(g,p,c,r=6):
 x,y=p;g.ellipse((x-r-3,y-r-3,x+r+3,y+r+3),fill=BG);g.ellipse((x-r,y-r,x+r,y+r),fill=c)
base=background(bounds,(mw,mh))
def panel(ci,clock):
 a=data[ci];k=max(0,int(np.searchsorted(a.time_s,clock,side='right')-1));row=a.iloc[k];pic=base.copy();g=ImageDraw.Draw(pic)
 for p,q in zip(plan[:-1],plan[1:]):g.line((*xy(*p,bounds,pic.size),*xy(*q,bounds,pic.size)),fill=MUTED,width=2)
 for point,label in [(ctx['gps'],'Home'),(ctx['B'],'Goal')]:
  x,y=xy(*point,bounds,pic.size);g.ellipse((x-8,y-8,x+8,y+8),outline=MUTED,width=2);g.text((x+12,y-22),label,font=font(18),fill=WHITE)
 done=a.iloc[:k+1]
 for cols,c,width in [(['true_x_km','true_y_km'],WHITE,3),(['est_x_km','est_y_km'],C[ci],2)]:
  pts=[xy(x,y,bounds,pic.size) for x,y in done[cols].to_numpy()]
  if len(pts)>1:g.line(pts,fill=c,width=width)
 truth=np.array([row.true_x_km,row.true_y_km]);est=np.array([row.est_x_km,row.est_y_km]);dot(g,xy(*truth,bounds,pic.size),WHITE);dot(g,xy(*est,bounds,pic.size),C[ci])
 ib=(truth[0]-.8,truth[0]+.8,truth[1]-.8,truth[1]+.8);ins=background(ib,(232,232));ig=ImageDraw.Draw(ins);p=xy(*est,ib,ins.size);rad=row.r95_m/1600*232
 if np.isfinite(rad) and rad<500:ig.ellipse((p[0]-rad,p[1]-rad,p[0]+rad,p[1]+rad),outline=C[ci],width=2)
 dot(ig,(116,116),WHITE,5);dot(ig,p,C[ci],5);pic.paste(ins,(mw-252,mh-252));g=ImageDraw.Draw(pic);g.rounded_rectangle((mw-252,mh-281,mw-20,mh-253),radius=4,fill=BG);g.text((mw-242,mh-277),'CLOSE-UP  /  1.6 km',font=font(16),fill=MUTED);g.text((22,18),'N ↑',font=font(20),fill=WHITE);bar=1/xrange*mw;g.line((22,mh-31,22+bar,mh-31),fill=MUTED,width=3);g.text((22,mh-61),'1 km',font=font(18),fill=MUTED)
 return pic,row,'Arrival declared' if clock>=a.time_s.iloc[-1] else ('Outbound' if row.leg=='out' else 'Returning')
proc=subprocess.Popen(['/opt/homebrew/bin/ffmpeg','-y','-loglevel','error','-f','rawvideo','-vcodec','rawvideo','-pix_fmt','rgb24','-s',f'{W}x{H}','-r',str(FPS),'-i','-','-an','-c:v','libx264','-preset','fast','-crf','18','-pix_fmt','yuv420p','-movflags','+faststart',str(O/'field_navigation.mp4')],stdin=subprocess.PIPE)
for i in range(36*FPS):
 im=Image.new('RGB',(W,H),BG);g=ImageDraw.Draw(im)
 if i<30*FPS:
  clock=float(np.clip((i/FPS-1)/27,0,1)*endtime);g.text((60,38),'GNSS-denied waypoint flight',font=font(46,True),fill=WHITE);g.text((62,102),'Example mission 01  /  25 m/s  /  GNSS at start only',font=font(24),fill=MUTED);g.text((1560,52),'SIMULATION',font=font(24,True),fill=WHITE)
  for c,name in enumerate(['PPM-Lite','Toroid 1 Hz']):
   left=60+c*920;g.rounded_rectangle((left,152,left+880,926),radius=16,fill=CARD);g.ellipse((left+24,177,left+35,188),fill=C[c]);g.text((left+48,168),name,font=font(26,True),fill=WHITE);pic,row,phase=panel(c,clock);im.paste(pic,(left+12,290));g=ImageDraw.Draw(im)
   for off,label,value in [(24,'Good readings',str(int(row.used))),(280,'Position error',f'{row.error_m:.0f} m'),(552,'Flight phase',phase)]:g.text((left+off,215),label,font=font(18),fill=MUTED);g.text((left+off,241),value,font=font(32,True),fill=WHITE)
  g.ellipse((62,948,74,960),fill=WHITE);g.text((85,942),'Actual aircraft',font=font(20),fill=WHITE);g.ellipse((302,948,314,960),fill=C[0]);g.ellipse((319,948,331,960),fill=C[1]);g.text((343,942),'Navigation estimate',font=font(20),fill=WHITE);g.text((950,942),'Circle: reported 95% radius',font=font(18),fill=MUTED);g.line((62,997,1858,997),fill=(43,60,77),width=5);g.line((62,997,62+1796*clock/endtime,997),fill=WHITE,width=5);g.text((62,1015),f'{clock:.0f} s',font=font(20),fill=WHITE);g.text((950,1015),'1 Hz replay  ·  Modeled aircraft and receiver',font=font(18),fill=MUTED)
 else:
  g.text((100,110),'100 simulated missions',font=font(54,True),fill=WHITE);g.text((102,190),'25 m/s  /  Reference aiding scenario',font=font(28),fill=MUTED)
  for x,label in [(100,'Sensor'),(650,'Typical flight error'),(1080,'Median home miss'),(1500,'Both goals ≤100 m')]:g.text((x,335),label,font=font(24),fill=MUTED)
  for c,case in enumerate(['Lite buffer','Toroid 1 Hz buffer']):
   r=summary[summary.case.eq(case)&summary.speed.eq(25)&summary.profile.eq('reference')].iloc[0];yy=430+c*145;g.ellipse((103,yy+14,117,yy+28),fill=C[c]);g.text((140,yy),['PPM-Lite','Toroid 1 Hz'][c],font=font(36,True),fill=WHITE)
   for x,value in [(650,f'{r.flight_error_median_m:.0f} m'),(1080,f'{r.home_median_m:.0f} m' if np.isfinite(r.home_median_m) else 'Not reached'),(1500,f'{round(r.joint_within100*100):.0f} / 100')]:g.text((x,yy),value,font=font(40,True),fill=WHITE)
  g.text((102,790),'Typical flight error: median of each flight’s median position error.',font=font(24),fill=MUTED);g.text((102,840),'Includes wind, measurement cycles and closed-loop steering.',font=font(24),fill=MUTED);g.text((102,950),'Simulation assumptions apply. Platform magnetic interference excluded.',font=font(22),fill=MUTED)
 if i in [0,12*FPS,29*FPS,35*FPS]:im.save(O/f'preview_{i//FPS:02d}.png')
 proc.stdin.write(im.tobytes())
proc.stdin.close();assert proc.wait()==0
print('Field-use animation complete')
