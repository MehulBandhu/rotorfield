"""Figures for the investor review. Numeric scales and mathematical symbols only."""
from pathlib import Path
from tempfile import TemporaryDirectory
import json
import subprocess
import sys
import numpy as np
import pandas as pd
import matplotlib as mpl
mpl.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import LinearSegmentedColormap, Normalize, LogNorm
from matplotlib.ticker import FormatStrFormatter
from matplotlib.patches import ConnectionPatch, Rectangle

ROOT=Path(__file__).resolve().parents[3]
A=ROOT/'docs/assets'
E=ROOT/'docs/evidence'
BG='#0a1024'
LINE='#455373'
SILVER='#b9cae4'
WHITE='#f5f9ff'
FROST='#7ff3e2'
AMBER='#ffb373'
BLUE='#9aaaff'
RED='#ff838a'
mpl.rcParams.update({'figure.facecolor':BG,'axes.facecolor':BG,'axes.edgecolor':LINE,
    'xtick.color':SILVER,'ytick.color':SILVER,'axes.labelcolor':WHITE,
    'axes.labelsize':14,'font.size':12,'axes.labelpad':5,'mathtext.fontset':'dejavusans',
    'axes.spines.top':False,'axes.spines.right':False,'axes.linewidth':.8,
    'xtick.major.size':3,'ytick.major.size':3,'xtick.major.pad':5,'ytick.major.pad':5,
    'grid.color':'#637396','grid.linewidth':.5,'grid.alpha':.32,
    'axes.grid':True,'axes.axisbelow':True,'axes.formatter.useoffset':False})
MAG=LinearSegmentedColormap.from_list("field",['#786bfa','#5299e4','#43d4ce','#ccf1c1','#ffe69b','#ff9368'])
LOSS=LinearSegmentedColormap.from_list('objective',['#b4ffdd','#54d4cf','#388db7','#345393','#2a3168','#1b224a','#101734'])
def export(fig,name):
    fig.savefig(A/('rf-'+name+'.png'),dpi=198)
    plt.close(fig)
def movie(fig,name,update,steps):
    if '--stills' not in sys.argv:
        with TemporaryDirectory() as temp:
            opts=['img2webp','-loop','0','-lossy','-q','91','-m','3']
            for i,(state,delay) in enumerate(steps):
                update(state)
                p=Path(temp)/f'{i:04}.png'
                fig.savefig(p,dpi=142)
                opts+=['-d',str(delay),str(p)]
            subprocess.run(opts+['-o',str(A/f'rf-{name}.webp')],check=True)
    update(steps[-1][0])
    export(fig,name)
def calibration():
    a=json.loads((E/'rf-calibration.json').read_text())
    probes=np.array(a['exploration_points'])
    path=np.array(a['gradient_path'])
    c,p,q,r,s,t=a['squared_objective_nt2']
    def score(x,y):
        return np.sqrt(c+p*x+q*y+r*x*x+s*x*y+t*y*y)
    cost=score(*probes.T)
    np.testing.assert_allclose(probes[np.argmin(cost)],path[0])
    np.testing.assert_allclose([1,0],path[-1],atol=1e-7)
    assert np.all(np.diff(score(*path.T))<1e-8)
    fig=plt.figure(figsize=(11,5.65))
    left=fig.add_axes([.081,.31,.385,.63])
    right=fig.add_axes([.586,.31,.373,.63])
    for ax,xlim,ylim,ticks,limits in [
       (left,(-.25,1.75),(-1.37,1.37),[5,10,20,40,80,140],(4.63,140)),
       (right,(.993,1.005),(-.19,.035),[4.64,4.8,5,5.2,5.4],(4.63,5.45))]:
        x,y=np.meshgrid(np.linspace(*xlim,700),np.linspace(*ylim,550))
        z=score(x,y)
        norm=LogNorm(*limits) if ax==left else Normalize(*limits)
        ax.grid(False)
        im=ax.imshow(z,origin='lower',extent=(*xlim,*ylim),aspect='auto',cmap=LOSS,norm=norm)
        ax.contour(x,y,z,levels=np.geomspace(4.64,138,18) if ax==left else np.linspace(4.64,5.4,13),
                   linewidths=.52,colors=WHITE,alpha=.47)
        ax.set(xlim=xlim,ylim=ylim,xlabel=r'$\alpha$',ylabel=r'$\beta$')
        ax.set_xticks([0,.5,1,1.5] if ax==left else [.994,.997,1.,1.003])
        ax.set_yticks([-1,-.5,0,.5,1] if ax==left else [-.15,-.10,-.05,0])
        ax.xaxis.set_major_formatter(FormatStrFormatter('%.1f' if ax==left else '%.3f'))
        ca=fig.add_axes([ax.get_position().x0,.146,ax.get_position().width,.029])
        ca.grid(False)
        cb=fig.colorbar(im,cax=ca,orientation='horizontal',ticks=ticks,format=FormatStrFormatter('%g'))
        cb.minorticks_off()
        cb.set_label('nT',labelpad=1)
        cb.outline.set_visible(False)
    left.add_patch(Rectangle((.993,-.19),.012,.225,facecolor='none',edgecolor=BG,lw=1.1))
    for b,corner in [(-.19,0),(.035,1)]:
        fig.add_artist(ConnectionPatch((1.005,b),(0,corner),left.transData,right.transAxes,
                   color=WHITE,ls=(0,(3,4)),alpha=.55,lw=.85,zorder=0))
    samples=left.scatter([],[],s=38,c=WHITE,edgecolor=BG,lw=.95,zorder=3)
    point=left.scatter([],[],s=105,c=AMBER,edgecolor=BG,lw=1.3,zorder=5)
    ring=left.scatter([],[],s=180,facecolor='none',edgecolor=WHITE,lw=1.3,zorder=4)
    right.plot(1,0,marker='+',ms=15,mew=1.7,color=BG)
    base,=right.plot([],[],lw=4.4,color=BG,solid_capstyle='round')
    line,=right.plot([],[],lw=2.15,color=AMBER,solid_capstyle='round')
    dots=right.scatter([],[],s=23,c=AMBER,edgecolor=BG,lw=.8,zorder=3)
    head=right.scatter([],[],s=114,c=AMBER,edgecolor=BG,lw=1.6,zorder=4)
    def update(k):
        j=min(k,31)
        best=probes[np.argmin(cost[:j+1])]
        samples.set_offsets(probes[:j+1])
        point.set_offsets(probes[j] if k<32 else path[k-32])
        ring.set_offsets(best)
        m=k-31
        tr=path[:max(m,0)]
        for o in (base,line):
            o.set_data(*tr.T)
        dots.set_offsets(tr[::10])
        head.set_offsets(tr[-1:])
    steps=[(k,100) for k in range(32)]
    indices=np.unique(np.r_[np.rint(np.linspace(0,165,75)),np.rint(np.geomspace(166,len(path)-1,15))]).astype(int)
    steps.extend((32+k,75) for k in indices)
    steps[-1]=(steps[-1][0],2400)
    movie(fig,'fit',update,steps)

def readings():
    d=pd.read_csv(E/'rf-readings.csv')
    fig,axs=plt.subplots(2,2,figsize=(11,5.6))
    fig.subplots_adjust(left=.102,right=.972,top=.94,bottom=.155,hspace=.21,wspace=.27)
    for j,(length,p) in enumerate(d.groupby('pass_s')):
        upper,lower=axs[:,j]
        for ax in [upper,lower]:
            ax.set_xlim(0,np.ceil(length))
            ax.set_xticks(np.arange(0,length+.5,5 if j==0 else 10))
            if j==0:
                ax.set_ylabel(r'$B$ (µT)')
        upper.plot(p.elapsed_s,p.raw_total_nt/1000,lw=.95,color=AMBER)
        upper.set_ylim((55.25,56.55) if j==0 else (45,51.5))
        upper.tick_params(labelbottom=False)
        upper.set_yticks([55.5,56,56.5] if j==0 else [46,48,50])
        lower.plot(p.elapsed_s,p.static_nt/1000,lw=.75,color=BLUE,alpha=.87)
        lower.plot(p.elapsed_s,p.final_nt/1000,lw=.8,color=FROST)
        lower.set(ylim=(41.85,42.30),xlabel=r'$t$ (s)',yticks=[41.9,42,42.1,42.2,42.3])
    export(fig,'readings')

def drift():
    d=pd.read_csv(E/'rf-drift-trials.csv')
    assert d.groupby('route').size().eq(101).all() and d.route.nunique()==100
    fig=plt.figure(figsize=(11,4.45))
    left=fig.add_axes([.092,.195,.465,.734])
    right=fig.add_axes([.675,.195,.297,.734])
    left.set(xlim=(0,10.1),ylim=(0,650),xticks=[0,2,4,6,8,10],yticks=[0,150,300,450,600],xlabel=r'$d$ (km)',ylabel=r'$e$ (m)')
    right.set(xlim=(-35,1310),ylim=(-35,1310),xticks=[0,400,800,1200],yticks=[0,400,800,1200],xlabel=r'$e_{0}$ (m)',ylabel=r'$e_{B}$ (m)')
    right.set_aspect('equal')
    right.plot([0,1300],[0,1300],ls=(0,(5,4)),lw=1.1,c=SILVER)
    curves=[]
    for col,color in [('dr_m',AMBER),('short_passes_m',FROST)]:
        m=d.pivot(index='km',columns='route',values=col)
        lo,v,hi=np.percentile(m,[10,50,90],axis=1)
        l,=left.plot([],[],lw=2.2,color=color)
        head,=left.plot([],[],marker='o',ms=7,mec=BG,mew=1.3,color=color)
        polygon=left.fill([],[],color=color,alpha=.16,lw=0)[0]
        curves.append((m.index.values,lo,v,hi,l,head,polygon))
    cloud=right.scatter([],[],s=25,edgecolor=BG,linewidth=.65,alpha=.93)
    def update(i):
        for km,lo,v,hi,l,head,poly in curves:
            x=km[:i+1]
            l.set_data(x,v[:i+1])
            head.set_data([km[i]],[v[i]])
            poly.set_xy(np.column_stack([np.r_[x,x[::-1]],np.r_[lo[:i+1],hi[:i+1][::-1]]]))
        p=d.loc[d.km==km[i],['dr_m','short_passes_m']].to_numpy()
        cloud.set_offsets(p)
        cloud.set_facecolors(np.where(p[:,0]>=p[:,1],FROST,RED))
    # Split the end pause across the loop boundary so single-frame previews show the data.
    steps=[(100,1400)]+[(i,78) for i in range(100)]+[(100,1800)]
    movie(fig,'paired',update,steps)
if __name__=='__main__':
    for fn in (calibration,readings,drift):
        if len(sys.argv)==1 or fn.__name__ in sys.argv or '--stills' in sys.argv:
            fn()
