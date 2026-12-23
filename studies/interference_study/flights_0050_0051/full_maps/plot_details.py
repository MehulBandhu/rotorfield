"""All-recorded maps and variability panels; observed tracks, no inferred field surface."""
from pathlib import Path
import json
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.colors import LogNorm,Normalize
from matplotlib.ticker import AutoMinorLocator,ScalarFormatter,MaxNLocator,NullFormatter
from matplotlib.collections import LineCollection
from mpl_toolkits.mplot3d.art3d import Line3DCollection

ROOT=Path(__file__).resolve().parent;O=ROOT/'results';F=ROOT/'figures';F.mkdir(exist_ok=True)
method=json.loads((ROOT/'METHOD.json').read_text());coverage=pd.read_csv(O/'coverage_and_scatter.csv')
plt.rcParams.update({'font.family':'sans-serif','font.sans-serif':['Helvetica','Arial','DejaVu Sans'],'font.size':9,
    'axes.labelsize':10,'axes.titlesize':10,'axes.linewidth':.8,'xtick.direction':'in','ytick.direction':'in','xtick.top':True,'ytick.right':True,'svg.fonttype':'none'})
def save(fig,name):
    for ext in ['png','svg']:fig.savefig(F/f'{name}.{ext}',dpi=240,bbox_inches='tight',pad_inches=.12)
    plt.close(fig)
def style(ax):
    ax.xaxis.set_minor_locator(AutoMinorLocator());ax.yaxis.set_minor_locator(AutoMinorLocator());ax.ticklabel_format(axis='y',style='plain',useOffset=False)
def segments(a,keys):
    xyz=a[keys].to_numpy();good=(np.diff(a.t.to_numpy())<.8)&np.isfinite(xyz[:-1]).all(axis=1)&np.isfinite(xyz[1:]).all(axis=1)
    return np.stack([xyz[:-1][good],xyz[1:][good]],axis=1),good

for n in [50,51]:
    allbins=pd.read_csv(O/f'flight{n}_all_recorded_0p5s.csv');allbins=allbins[allbins.map_ok].copy()
    for scope in ['airborne','whole_recording']:
        a=allbins[allbins.fully_powered].copy() if scope=='airborne' else allbins.copy()
        fig,axs=plt.subplots(2,1,sharex=True,sharey=True,figsize=(6.7,10.4),layout='constrained')
        fieldnorm=Normalize(a.mean_nt.min(),a.mean_nt.max());sdev=a.sd_nt.dropna();errnorm=LogNorm(max(1,float(sdev.min())),float(sdev.max()))
        cx=(a.right_m.max()+a.right_m.min())/2;cy=(a.forward_m.max()+a.forward_m.min())/2
        half=max(a.right_m.max()-a.right_m.min(),a.forward_m.max()-a.forward_m.min())*.56
        for j,(ax,col,norm,cmap,label) in enumerate([(axs[0],'mean_nt',fieldnorm,'viridis','0.5 s mean field (nT)'),
            (axs[1],'sd_nt',errnorm,'magma','Within-window SD (nT; log scale)')]):
            ax.plot(a.right_m.mask(a.t.diff().gt(.8)),a.forward_m.mask(a.t.diff().gt(.8)),c='#dddddd',lw=.5,zorder=0)
            im=ax.scatter(a.right_m,a.forward_m,c=a[col],norm=norm,cmap=cmap,s=21,edgecolors='none',alpha=.92)
            ax.scatter(0,0,marker='^',c='#333333',s=30,zorder=4)
            ax.set_xlim(cx-half,cx+half);ax.set_ylim(cy-half,cy+half);ax.set_aspect('equal',adjustable='box');ax.set_ylabel('Forward from first takeoff (m)');style(ax)
            cb=fig.colorbar(im,ax=ax,pad=.025,fraction=.045);cb.set_label(label)
            ax.set_anchor('C')
            if j==1:
                ticks=[v for v in [1,2,5,10,20,50,100,200,500,1000] if errnorm.vmin<=v<=errnorm.vmax]
                cb.set_ticks(ticks);cb.set_ticklabels([str(v) for v in ticks])
                cb.ax.yaxis.set_minor_formatter(NullFormatter())
            ax.set_title('Mean field' if j==0 else 'Variability, not absolute error',loc='left',pad=8,fontsize=10)
        axs[1].set_xlabel('Right from first takeoff (m)')
        fig.suptitle(f'Flight {n}: '+('all powered-flight observations' if scope=='airborne' else 'whole recording, including ground')+'\n0.5 s scalar means',x=.12,ha='left',fontsize=11)
        save(fig,f'flight{n}_field_variability_{scope}')

    a=allbins[allbins.fully_powered&allbins.pressure_m.notna()].copy()
    fieldnorm=Normalize(a.mean_nt.min(),a.mean_nt.max())
    # Geometry is actual GPS local plane + pressure altitude; no interpolation between flight lines.
    fig=plt.figure(figsize=(8,6.3));ax=fig.add_subplot(111,projection='3d')
    seg,good=segments(a,['right_m','forward_m','pressure_m']);lc=Line3DCollection(seg,cmap='viridis',norm=fieldnorm,linewidth=1.8);lc.set_array(a.mean_nt.to_numpy()[:-1][good]);ax.add_collection3d(lc)
    im=ax.scatter(a.right_m,a.forward_m,a.pressure_m,c=a.mean_nt,cmap='viridis',norm=fieldnorm,s=9,depthshade=False)
    ax.plot(a.right_m.mask(a.t.diff().gt(.8)),a.forward_m.mask(a.t.diff().gt(.8)),zs=0,zdir='z',c='#cccccc',lw=.6,alpha=.55)
    ax.set_xlabel('Right (m)',labelpad=8);ax.set_ylabel('Forward (m)',labelpad=8);ax.set_zlabel('Pressure altitude above launch (m)',labelpad=9)
    ax.set_title(f'Flight {n}: recorded 3D trajectory, coloured by field',loc='left',pad=18)
    ax.set_box_aspect(np.maximum(a[['right_m','forward_m','pressure_m']].max().to_numpy()-a[['right_m','forward_m','pressure_m']].min().to_numpy(),1))
    ax.view_init(elev=25,azim=-58);ax.tick_params(labelsize=8);ax.zaxis.set_major_locator(MaxNLocator(5))
    for axis in [ax.xaxis,ax.yaxis,ax.zaxis]:axis.pane.fill=False;axis._axinfo['grid']['color']=(.85,.85,.85,.5)
    cb=fig.colorbar(im,ax=ax,shrink=.62,pad=.12,fraction=.035);cb.set_label('Mean field (nT)')
    fig.subplots_adjust(left=.02,right=.89,top=.91,bottom=.04);save(fig,f'flight{n}_3d_trajectory')

    # Field-space representation is a measured ribbon, not a fabricated geographic surface.
    fig=plt.figure(figsize=(8,6));ax=fig.add_subplot(111,projection='3d')
    seg,good=segments(a,['right_m','forward_m','mean_nt']);lc=Line3DCollection(seg,cmap='viridis',norm=fieldnorm,linewidth=1.7);lc.set_array(a.mean_nt.to_numpy()[:-1][good]);ax.add_collection3d(lc)
    im=ax.scatter(a.right_m,a.forward_m,a.mean_nt,c=a.mean_nt,cmap='viridis',norm=fieldnorm,s=9,depthshade=False)
    ax.set_xlabel('Right (m)',labelpad=8);ax.set_ylabel('Forward (m)',labelpad=8);ax.set_zlabel('Total field (nT)',labelpad=11)
    ax.set_title(f'Flight {n}: measured magnetic-field track',loc='left',pad=18);ax.set_box_aspect([1,1,.7]);ax.view_init(28,-56)
    ax.zaxis.set_major_locator(MaxNLocator(5));fmt=ScalarFormatter(useOffset=False);fmt.set_scientific(False);ax.zaxis.set_major_formatter(fmt);ax.tick_params(labelsize=8)
    for axis in [ax.xaxis,ax.yaxis,ax.zaxis]:axis.pane.fill=False;axis._axinfo['grid']['color']=(.85,.85,.85,.5)
    cb=fig.colorbar(im,ax=ax,shrink=.62,pad=.12,fraction=.035);cb.set_label('Mean field (nT)')
    fig.subplots_adjust(left=.02,right=.89,top=.91,bottom=.04);save(fig,f'flight{n}_3d_field_track')

far=pd.read_csv(O/'flight50_farthest_run_0p5s.csv');peak=method['farthest_run']['event_t_s']
fig,axs=plt.subplots(3,1,sharex=True,figsize=(8,6),gridspec_kw={'height_ratios':[2,1,1],'hspace':.1})
axs[0].errorbar(far.t,far.mean_nt,yerr=far.sd_nt,fmt='o-',c='#0072B2',ms=2.7,lw=.75,elinewidth=.5,capsize=1,label='0.5 s mean ± within-bin SD')
axs[0].set_title('Flight 50: farthest reported horizontal run only',loc='left',pad=10);axs[0].set_ylabel('Total field (nT)');axs[0].legend(frameon=False,fontsize=8)
axs[1].plot(far.t,far.pressure_m,c='#D55E00',lw=.85);axs[1].set_ylabel('Pressure height (m)')
axs[2].plot(far.t,far.radius_m,c='#009E73',lw=.85);axs[2].set_ylabel('GPS radius (m)');axs[2].set_xlabel('Time from recording start (s)')
for ax in axs:ax.axvline(peak,c='#777777',ls='--',lw=.65);style(ax);ax.set_xlim(far.t.min(),far.t.max())
fig.subplots_adjust(left=.12,right=.98,top=.92,bottom=.1);save(fig,'flight50_farthest_run_time')

fig,(ax,ah)=plt.subplots(2,1,sharex=True,figsize=(7.7,5),gridspec_kw={'height_ratios':[2,1],'hspace':.08})
for direction,c,marker in [('Outward','#0072B2','o'),('Return','#D55E00','^')]:
    s=far[far.direction==direction]
    ax.errorbar(s.radius_m,s.mean_nt,yerr=s.sd_nt,fmt=marker+'-',ms=3,lw=.75,elinewidth=.4,capsize=1,c=c,label=direction)
    ah.plot(s.radius_m,s.pressure_m,marker+'-',c=c,ms=3,lw=.75)
ax.set_title('Farthest run: field versus horizontal radius',loc='left',pad=10);ax.set_ylabel('Total field (nT)');ax.legend(frameon=False,fontsize=8)
ah.set_ylabel('Pressure height (m)');ah.set_xlabel('GPS radius from first takeoff (m)')
for axis in [ax,ah]:style(axis)
fig.subplots_adjust(left=.12,right=.98,top=.92,bottom=.12);save(fig,'flight50_farthest_run_radius')

fig,ax=plt.subplots(figsize=(6.4,5));im=ax.scatter(far.right_m,far.forward_m,c=far.mean_nt,cmap='viridis',s=23)
ax.plot(far.right_m,far.forward_m,c='#cccccc',lw=.6,zorder=0)
for direction,marker in [('Outward','o'),('Return','^')]:
    s=far[far.direction==direction];ax.scatter(s.right_m,s.forward_m,c=s.mean_nt,cmap='viridis',vmin=far.mean_nt.min(),vmax=far.mean_nt.max(),marker=marker,s=25,label=direction)
ax.set_aspect('equal',adjustable='datalim');ax.set_title('Flight 50: farthest-run GPS track',loc='left',pad=10);ax.set_xlabel('Right (m)');ax.set_ylabel('Forward (m)');ax.legend(frameon=False,fontsize=8);style(ax)
fig.colorbar(im,ax=ax,pad=.03,label='0.5 s mean field (nT)');fig.tight_layout(pad=1);save(fig,'flight50_farthest_run_gps')
print('Rendered full airborne/whole-record field+SD maps, 3D tracks and farthest-run comparisons.')
