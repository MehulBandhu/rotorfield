"""Figures for the README. Run from any directory. See docs/locking.md for the inputs."""
from pathlib import Path
import os
import numpy as np
import pandas as pd
import matplotlib as mpl
mpl.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.colors import LinearSegmentedColormap
from matplotlib.ticker import StrMethodFormatter
from matplotlib.lines import Line2D
from pyproj import Geod
from PIL import Image
import shutil

root=Path(__file__).resolve().parents[3]
assets=root/'docs/assets'
ev=root/'docs/evidence'
blue,red,ink,grey,grid,teal='#285caa','#bb4a34','#172943','#54657c','#dfe6ee','#21867f'
palette=LinearSegmentedColormap.from_list('field',['#214783','#5589c1','#b6d4e8','#f6f4ee','#f2c1ad','#d87c64','#9f332c'],N=1024)
mpl.rcParams.update({'font.size':13,'font.family':'DejaVu Sans','text.color':ink,'axes.labelcolor':ink,
    'xtick.color':grey,'ytick.color':grey,'xtick.major.size':0,'ytick.major.size':0,
    'axes.spines.top':False,'axes.spines.right':False,'axes.edgecolor':grid,
    'axes.labelpad':9,'xtick.major.pad':8,'ytick.major.pad':7,'lines.solid_capstyle':'round',
    'figure.facecolor':'white','savefig.facecolor':'white','legend.frameon':False})
def save(fig,name):
    p=assets/(name+'.png')
    fig.savefig(p,dpi=190)
    plt.close(fig)
    if os.getenv('THUMBS'):
        img=Image.open(p);img.thumbnail((800,500))
        img.save(Path(os.getenv('THUMBS'))/(name+'.png'))
def frame(ax):
    ax.set_axisbelow(True)
    ax.grid(axis='y',color=grid,lw=.8)
def sites():
    df=pd.read_csv(ev/'flight44-47-sites.csv').set_index('flight').loc[[44,45,47,46]]
    az,_,d=Geod(ellps='WGS84').inv(np.repeat(df.longitude.iloc[0],4),np.repeat(df.latitude.iloc[0],4),df.longitude.values,df.latitude.values)
    x,y=np.sin(np.deg2rad(az))*d,np.cos(np.deg2rad(az))*d
    b,dev=df.tl_mean_nt.values,df.tl_sd_nt.values
    fig=plt.figure(figsize=(12,6.3))
    ax=fig.add_axes([.101,.2,.382,.728])
    rect=[-405,1195,-1230,370]
    xx,yy=np.meshgrid(np.linspace(*rect[:2],900),np.linspace(*rect[2:],900))
    w=1/np.maximum(.01,(xx[:,:,None]-x)**2+(yy[:,:,None]-y)**2)
    z=(w@b)/w.sum(2)
    im=ax.imshow(z,extent=rect,origin='lower',cmap=palette,vmin=41850,vmax=42100,interpolation='bilinear')
    ax.set(xticks=[0,400,800],yticks=[-1000,-500,0],xlabel='East (m)',ylabel='North (m)')
    for i,(u,v) in enumerate(zip(x,y)):
        ax.scatter(u,v,s=112,fc=ink if i!=3 else 'white',ec='white' if i!=3 else ink,lw=2)
        ax.annotate('ABCD'[i],(u,v),xytext=[(14,-11),(-23,3),(-24,4),(13,6)][i],textcoords='offset points',weight='bold',fontsize=16)
    cb=fig.colorbar(im,cax=fig.add_axes([.101,.064,.382,.021]),orientation='horizontal',ticks=[41850,41975,42100])
    cb.outline.set_visible(False);cb.ax.tick_params(labelsize=11)
    cb.ax.xaxis.set_major_formatter(StrMethodFormatter('{x:,.0f}'))
    ax=fig.add_axes([.55,.226,.416,.668])
    ax.set(ylim=(-.55,3.55),xlim=(41800,42160),yticks=[3,2,1,0],yticklabels=list('ABCD'),xticks=[41850,41950,42050,42150],xlabel='Total field (nT)')
    ax.xaxis.set_major_formatter(StrMethodFormatter('{x:,.0f}'))
    ax.set_axisbelow(True);ax.grid(axis='x',lw=.8,c=grid)
    ax.spines['left'].set_visible(False)
    for i,(val,sd,ht) in enumerate(zip(b,dev,df.height_m)):
        j=3-i
        ax.hlines(j,41800,42160,color=grid,linewidth=.8)
        ax.errorbar(val,j,xerr=sd,fmt='o',capsize=5,ms=9,mfc=ink if i!=3 else 'white',mec=ink,lw=1.7,color=ink)
        ax.text(val,j+.23,f'{val:,.1f} ± {sd:.1f}',ha='center',fontsize=12.5)
        ax.text(val,j-.3,f'{ht:.1f} m',ha='center',color=grey,fontsize=12)
    save(fig,'flight-site-gradient')

def heights():
    raw=root/'studies/interference_study/flights_0041_0043/results'
    dst=ev/'terrace-height.csv'
    if (raw/'flight_41_native.csv').is_file():
        data=[]
        for k in [41,42,43]:
            a=pd.read_csv(raw/f'flight_{k}_native.csv',low_memory=False)
            a=a[a.in_flight_span & a.lidar_valid & a.armed & (a.discharge_a>=12)]
            b=a.groupby(a.t.astype(int)).agg(n=('t','size'),h=('height_m','median'),f=('corrected_total_nt','mean'),s=('corrected_total_nt','std'))
            b=b[b.n>=25].copy()
            b['flight']=k
            data.append(b)
        pd.concat(data).rename_axis('second').rename(columns=dict(h='clearance_m',s='sd_nt',f='mean_nt')).to_csv(dst,float_format='%.7f')
    df=pd.read_csv(dst)
    fig,axes=plt.subplots(1,2,figsize=(12,4.82))
    fig.subplots_adjust(left=.085,right=.97,wspace=.32,bottom=.19,top=.845)
    ax=axes[0];frame(ax)
    for i,(k,g) in enumerate(df.groupby('flight')):
        points=g.groupby(pd.cut(g.clearance_m,[.5,1.5,2.5,3.5,4.5,6.5]),observed=True).agg(h=('clearance_m','median'),s=('sd_nt','median'),n=('n','size')).dropna()
        print(k,points.round(2).values.tolist())
        ax.plot(points.h,points.s,marker=['o','s','^'][i],ms=7,lw=2,color=[blue,teal,red][i],label=f'Run {i+1}')
    ax.set(xlim=(.4,6.5),xticks=np.arange(1,7),ylim=(0,165),yticks=np.arange(0,165,30),xlabel='Height above terrace (m)',ylabel='Within-second SD (nT)')
    ax=axes[1];frame(ax)
    for i,w in enumerate([5,20,100]):
        x=np.linspace(0,10,301)
        ax.plot(x,100*np.exp(-2*np.pi*x/w),c=[red,teal,blue][i],ls=[':', '--','-'][i],lw=2.6,label=f'{w} m')
    ax.set(xlim=(0,10),ylim=(0,105),xlabel='Additional height (m)',ylabel='Amplitude remaining (%)')
    for i,ax in enumerate(axes):
        ax.legend(ncols=3,loc='lower center',bbox_to_anchor=(.5,1.015),fontsize=12,columnspacing=1.2,handlelength=1.7,handletextpad=.5)
    save(fig,'terrace-height')

def lock():
    t=pd.read_csv(ev/'lock-example.csv')
    x=t.distance_m.values/1000;e=t.error_m.values;r=t.nominal_radius_m.values
    b=(t.seconds>=60)&(e>200)&(r<=200)&(t.updates.diff(10)>=5)
    blocks=b.ne(b.shift()).cumsum()
    flag=b&(b.groupby(blocks).transform('sum')>=10)
    fig=plt.figure(figsize=(12,4.52));ax=fig.add_axes([.086,.20,.878,.64]);frame(ax)
    ax.axhline(200,ls=':',color=red,lw=1.3)
    ax.fill_between(x,0,270,where=flag,fc='#f9e3d8',alpha=.85)
    ax.plot(x,e,c=blue,lw=2.05,label='Position error')
    ax.plot(x,r,c=grey,ls='--',lw=1.8,label='Nominal 95% radius')
    ax.plot(x,np.where(flag,e,np.nan),color=red,lw=2.6,label='Flagged interval')
    ax.scatter(x[-1],e[-1],c=blue,s=44,clip_on=False)
    ax.set(xlim=(0,20),ylim=(0,270),xticks=np.arange(0,21,2),xlabel='Distance flown (km)',ylabel='Distance (m)')
    ax.legend(ncols=3,bbox_to_anchor=(.5,1.03),loc='lower center',fontsize=12)
    save(fig,'lock-recovery')

def reconstruction():
    folder=Path(os.environ.get('MAP_PREDICT',Path.home()/'projects/orca-magnav-drive/mappredict'))
    pth=folder/'viz_data/n2_gauss/background.npz'
    if not pth.exists():
        print('Local survey needed for border figure.');return
    for k in ('prediction_range','border_skill_test','tile_table_test'):
        shutil.copyfile(folder/'results'/f'{k}.csv',ev/f'reconstruction-{k}.csv')
    p=np.load(pth)
    crop=np.s_[480:580,500:600]
    real=p['survey_map_nT'][crop];mask=p['hidden'][crop]
    guess=p['filter_map_nT'][crop]
    assert np.all(p['square'][crop]) and np.allclose(real[~mask],guess[~mask])
    ref=np.nanmedian(real[~mask])
    width=np.ceil(np.nanpercentile(abs(real-ref),98)/25)*25
    print('Border display centre, half-width',ref,width)
    fig=plt.figure(figsize=(12,4.92))
    for i,array in enumerate([np.where(mask,np.nan,real),guess,real]):
        ax=fig.add_axes([.013+.332*i,.217,.311,.759])
        ax.set_facecolor('#f1f4f7')
        im=ax.imshow(array-ref,extent=(0,10,0,10),origin='lower',cmap=palette,vmin=-width,vmax=width,interpolation='nearest')
        ax.contour(np.linspace(.05,9.95,100),np.linspace(.05,9.95,100),mask.astype(float),[.5],colors=ink,linewidths=1.2,linestyles='dashed')
        ax.set(xticks=[],yticks=[])
        for spine in ax.spines.values():spine.set_visible(False)
        if i==0:
            ax.plot([7.2,9.2],[8.8,8.8],lw=2.8,c=ink)
            ax.text(8.2,9.05,'2 km',ha='center',fontsize=11)
    cb=fig.colorbar(im,cax=fig.add_axes([.27,.134,.46,.027]),orientation='horizontal',ticks=[-width,-width/2,0,width/2,width])
    cb.outline.set_visible(False)
    cb.ax.set_xlabel('Field relative to the known median (nT)',fontsize=12,labelpad=4)
    save(fig,'survey-border')
if __name__=='__main__':
    sites();heights();lock();reconstruction()

