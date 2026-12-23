"""Location plots use only GPS samples. Paths, when drawn, indicate sample order."""
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
from matplotlib.colors import Normalize
from matplotlib.ticker import FormatStrFormatter
from pyproj import Transformer
from science import E, BG, LINE, WHITE, SILVER, FROST, BLUE, AMBER, MAG, export

def track():
    d=pd.read_csv(E/'rf-track.csv')
    a=pd.read_csv(E/'rf-transect.csv')
    fig=plt.figure(figsize=(11,5.3))
    m=fig.add_axes([.063,.174,.30,.76])
    t=fig.add_axes([.54,.606,.43,.328])
    h=fig.add_axes([.54,.174,.43,.326])
    m.set(xlabel=r'$x$ (m)',ylabel=r'$y$ (m)',xlim=(-5,17),ylim=(-2,27),xticks=[-5,0,5,10,15],yticks=[0,5,10,15,20,25])
    m.set_aspect('equal')
    other=d.loc[d.excursion==0]
    m.scatter(other.right_m,other.forward_m,s=7,c=SILVER,alpha=.44,edgecolor='none')
    m.scatter(0,0,s=115,c=WHITE,marker='+',linewidth=1.6)
    t.set(xlim=(-.45,28),ylim=(40.50,42.4),yticks=[40.5,41,41.5,42],ylabel=r'$B$ (µT)')
    h.set(xlim=t.get_xlim(),ylim=(4,13),yticks=[5,7,9,11,13],xlabel=r'$t$ (s)',ylabel=r'$h$ (m)')
    t.tick_params(labelbottom=False)
    norm=Normalize(40.6,42.3)
    colors=MAG(norm(a.mean_nt/1000))
    m.plot(a.right_m,a.forward_m,color=WHITE,lw=1.4,alpha=.69,zorder=2)
    t.plot(a.elapsed_s,a.mean_nt/1000,color=WHITE,lw=1,alpha=.74)
    h.plot(a.elapsed_s,a.pressure_m,color=SILVER,lw=1.3)
    for leg,marker in enumerate(['o','D']):
        mask=a.return_leg==leg
        b=a.loc[mask]
        for ax,x,y,size in [(m,b.right_m,b.forward_m,49),(t,b.elapsed_s,b.mean_nt/1000,29),(h,b.elapsed_s,b.pressure_m,22)]:
            ax.scatter(x,y,c=colors[mask] if ax!=h else SILVER,s=size if leg==0 else .78*size,marker=marker,edgecolor=BG,linewidth=.68,zorder=3)
    ca=fig.add_axes([.407,.174,.011,.76])
    ca.grid(False)
    bar=fig.colorbar(plt.cm.ScalarMappable(norm=norm,cmap=MAG),cax=ca,ticks=[40.7,41.2,41.7,42.2])
    bar.ax.yaxis.set_ticks_position('left')
    bar.ax.tick_params(labelsize=10,pad=2)
    bar.outline.set_visible(False)
    ca.set_title('µT',size=11,color=WHITE)
    export(fig,'transect')

def sites():
    a=pd.read_csv(E/'flight44-47-sites.csv')
    proj=Transformer.from_crs(4326,32643,always_xy=True)
    x,y=proj.transform(a.longitude.to_numpy(),a.latitude.to_numpy())
    x-=x[0];y-=y[0]
    fig=plt.figure(figsize=(11,5))
    m=fig.add_axes([.108,.185,.366,.745])
    p=fig.add_axes([.603,.185,.358,.745])
    m.set(xlim=(-260,1030),ylim=(-1050,270),xticks=[0,400,800],xlabel=r'$E$ (m)',ylabel=r'$N$ (m)')
    m.set_aspect('equal')
    p.set(xlim=(41800,42155),ylim=m.get_ylim(),xlabel=r'$B$ (nT)',ylabel=r'$N$ (m)',xticks=[41850,41950,42050,42150])
    for ax in (m,p):
        ax.set_yticks([-1000,-750,-500,-250,0,250])
    for i,item in enumerate(a.itertuples()):
        c=[FROST,BLUE,SILVER,AMBER][i]
        mark=['o','s','D','^'][i]
        style=dict(marker=mark,ms=10,mec=c,mfc=c if item.qualifies else BG,mew=1.45)
        m.plot(x[i],y[i],**style)
        p.errorbar(item.tl_mean_nt,y[i],xerr=item.tl_sd_nt,color=c,capsize=5,lw=1.4,**style)
    export(fig,'sites')
if __name__=='__main__':
    track()
    sites()
