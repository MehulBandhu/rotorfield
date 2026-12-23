"""Render an along-track profile directly from the archived Block-8 grid.
Run from the repo root with a path to present/data. No imagery or added field texture.
"""
import argparse
import json
import subprocess
from pathlib import Path
from tempfile import TemporaryDirectory

import matplotlib as mpl
mpl.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.colors import LinearSegmentedColormap
from matplotlib.backends.backend_agg import FigureCanvasAgg
import numpy as np
from scipy.ndimage import gaussian_filter, map_coordinates, uniform_filter
from scipy.interpolate import RectBivariateSpline

ROOT=Path(__file__).resolve().parents[3]
ASSETS=ROOT/'docs/assets'
EVIDENCE=ROOT/'docs/evidence'
WIDTH, HEIGHT = 12, 5.28
LEFT, RIGHT = .087,.953
FIELD=(.387,1.0)
Y0 = .697
W = RIGHT-LEFT
NIGHT=np.array([7,13,30])
LINE='#92f8ea'
ICE='#efffff'
def smooth(x):
    a=np.clip(x,0,1)
    return a*a*(3-2*a)

def survey(folder):
    with np.load(folder/'truth80.npz') as db:
        B=db['map80']
        x0,y0=db['x'][0],db['y'][0]
        dx=float(db['dx'])
        assert np.isclose(dx,.1) and np.isclose(db['agl'],.08)
    vertices=np.array(json.loads((folder/'routes_random2.json').read_text())['vertices_km'][1])
    p,q=vertices[:2]
    u=(q-p)/np.linalg.norm(q-p)
    assert np.linalg.norm(q-p)>12
    def ij(x,y):
        return [(p[1]+u[1]*x+u[0]*y-y0)/dx,(p[0]+u[0]*x-u[1]*y-x0)/dx]
    # Sample the archived 100 m grid bilinearly along the illustrative line.
    d=np.linspace(0,10,1001)
    z=map_coordinates(B,ij(d,0),order=1)
    assert np.isfinite(z).all() and z.min()>-240 and z.max()<460
    coords=np.array(ij(np.array([-2,-2,12,12]),np.array([-3,3,-3,3])))
    y1,x1=np.floor(coords.min(axis=1)).astype(int)-6
    y2,x2=np.ceil(coords.max(axis=1)).astype(int)+6
    section=B[y1:y2,x1:x2]
    assert np.isfinite(section).all()
    spline=RectBivariateSpline(np.arange(y1,y2),np.arange(x1,x2),section)
    return d,z,lambda x,y:spline.ev(*ij(x,y))

def relief(grid):
    # Plan view with hillshading calculated from field gradients.
    nx=2400
    ny=round(nx*HEIGHT/WIDTH*(FIELD[1]-FIELD[0]))
    scale=nx*W/10
    centre=nx*HEIGHT/WIDTH*(1-Y0)
    x=(np.arange(nx)+.5-nx*LEFT)/scale
    y=(centre-np.arange(ny)-.5)/scale
    b=grid(x[None,:],y[:,None])
    gy,gx=np.gradient(b*scale/370)
    inv=1/np.sqrt(1+gx*gx+gy*gy)
    sun=np.maximum(0,(.73*gx+.49*gy+.48)*inv)
    rim=np.maximum(0,(-.75*gx-.31*gy+.59)*inv)
    shine=np.maximum(0,(.41*gx+.29*gy+.865)*inv)**24
    occlusion=np.clip((b-uniform_filter(b,size=149))/115,-1,1)
    high=np.clip((b+230)/600,0,1)
    cmap=LinearSegmentedColormap.from_list('ocean',['#101631','#243262','#385389','#508ac1','#6dcbd9','#c0e8ef'],N=2048)
    rgb=cmap(high)[...,:3]*255.
    rgb*=np.clip(.46+.71*sun+.2*occlusion,.23,1.45)[:,:,None]
    rgb+=shine[...,None]*np.array([31,39,45])+rim[...,None]**7*np.array([17,16,48])
    grad=np.maximum(np.hypot(gy,gx)*370/scale,.001)
    for step,radius,opacity in [(25,.74,.25),(100,1.35,.45)]:
        dist=np.abs((b+.5*step)%step-.5*step)/grad
        alpha=(np.exp(-.5*(dist/radius)**2)*opacity)[...,None]
        rgb=rgb*(1-alpha)+np.array([220,242,255])*alpha
    fade=smooth((ny-np.arange(ny))/(ny*.24))[:,None]*smooth((np.arange(ny)+ny*.04)/(ny*.21))[:,None]
    fade*=.97
    side=.6+.4*smooth(np.minimum(x+1.0,10.6-x)/1.15)
    out=NIGHT+(rgb-NIGHT)*(fade*side[None,:])[...,None]
    return np.clip(out,0,255).astype(np.uint8)

def draw(folder,test):
    dist,signal,grid=survey(folder)
    pixels=relief(grid)
    f=plt.figure(figsize=(WIDTH,HEIGHT),dpi=150,facecolor='#070d1e')
    top=f.add_axes((0,0,1,1),frameon=False)
    top.set(xlim=(0,1),ylim=(0,1))
    top.axis('off')
    top.imshow(pixels,extent=(0,1,*FIELD),aspect='auto',interpolation='lanczos')
    pathx=LEFT+W*dist/10
    pathy=np.full_like(dist,Y0)
    top.plot(pathx,pathy,lw=3.1,color='#06112c',alpha=.62)
    top.plot(pathx,pathy,lw=1.2,color='#d4e3ff',alpha=.88,ls=(0,(2,3)))
    g=f.add_axes([LEFT,.101,W,.283],facecolor='none')
    g.set(xlim=(0,10),ylim=(-250,465),xticks=np.arange(0,11,2),yticks=[-200,0,200,400])
    g.tick_params(length=0,labelsize=12.8,pad=7,colors='#c4d3e9')
    g.set_xticklabels(['0','2','4','6','8','10 km'])
    g.set_yticklabels(['−200','0','200','400 nT'])
    for side in g.spines.values():
        side.set_visible(False)
    g.grid(visible=True,color='#949fc3',alpha=.19,lw=.65)
    g.axhline(0,color='#939fcb',lw=.8,alpha=.37)
    g.plot(dist,signal,color='#798bb2',lw=1.45,alpha=.74)
    front,=top.plot([],[],c=ICE,lw=1.65)
    beam,=top.plot([],[],c=ICE,lw=1,alpha=.85,zorder=4)
    trail,=g.plot([],[],c=LINE,lw=1.86)
    levels=np.linspace(0,1,26)
    for a,b in zip(levels[:-1],levels[1:]):
        g.fill_between(dist,signal-a*(signal+250),signal-b*(signal+250),color=LINE,alpha=.012+.068*(1-a)**2,lw=0)
    # Highlight a single corresponding sample in the plan view and the profile.
    dots=[]
    for ax,forms in [(top,[(44,.07,LINE,'none'),(28,.17,LINE,'none'),(20,.94,'none',ICE),(11,1,ICE,'#102340')]),
                     (g,[(20,.16,LINE,'none'),(10,1,LINE,'#0b1727')])]:
        dots.append([ax.plot([],[],marker='o',ms=s,alpha=op,mfc=c,mec=e,mew=1.22,zorder=7,clip_on=False)[0] for s,op,c,e in forms])
    def update(i):
        front.set_data(pathx[:i+1],pathy[:i+1])
        trail.set_data(dist[:i+1],signal[:i+1])
        beam.set_data([pathx[i]]*2,[pathy[i],.101+.283*(signal[i]+250)/715])
        for artists,x,y in zip(dots,[pathx[i],dist[i]],[pathy[i],signal[i]]):
            for art in artists:
                art.set_data([x],[y])
    update(617)
    if test:
        f.savefig(test,dpi=150)
        return
    np.savetxt(EVIDENCE/'rf-section.csv',np.c_[dist,signal],header='distance_km,anomaly_nt',comments='',delimiter=',',fmt=['%.2f','%.6f'])
    f.savefig(ASSETS/'rf-section.png',dpi=180)
    with TemporaryDirectory() as tmp:
        command=['img2webp','-loop','0','-lossy','-q','94','-m','4']
        f.set_dpi(120)
        canvas=FigureCanvasAgg(f)
        canvas.draw()
        for j,i in enumerate(np.rint(np.linspace(0,1000,241)).astype(int)):
            update(i)
            frame=Path(tmp)/f'{j:04d}.png'
            canvas.print_png(frame,pil_kwargs={'compress_level':1})
            command+=['-d',str(1350 if j==240 else 45),str(frame)]
        subprocess.run(command+['-o',str(ASSETS/'rf-section.webp')],check=True)
if __name__=='__main__':
    parser=argparse.ArgumentParser()
    parser.add_argument('folder',type=Path)
    parser.add_argument('--test',type=Path)
    args=parser.parse_args()
    draw(args.folder,args.test)
