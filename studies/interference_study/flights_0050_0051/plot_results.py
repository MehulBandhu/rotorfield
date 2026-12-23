"""Individual scientific figures; no spatial field interpolation or mean alignment."""
from pathlib import Path
import json
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.ticker import AutoMinorLocator
from matplotlib.lines import Line2D
from matplotlib.colors import Normalize

ROOT=Path(__file__).resolve().parent;O=ROOT/'results';F=ROOT/'figures'
summary=pd.read_csv(O/'summary.csv').set_index('flight')
bins=pd.read_csv(O/'all_scalar_1s.csv');profile=bins[bins.profile_ok&bins.pressure_m.ge(.5)]
native={n:pd.read_csv(O/f'flight_{n}_calibrated_native.csv') for n in [50,51]}
plt.rcParams.update({'font.family':'sans-serif','font.sans-serif':['Helvetica','Arial','DejaVu Sans'],'font.size':9,
    'axes.labelsize':10,'axes.titlesize':10,'axes.linewidth':.8,'xtick.direction':'in','ytick.direction':'in','xtick.top':True,'ytick.right':True,'svg.fonttype':'none'})
def style(ax):
    ax.xaxis.set_minor_locator(AutoMinorLocator());ax.yaxis.set_minor_locator(AutoMinorLocator());ax.ticklabel_format(axis='y',style='plain',useOffset=False)
def save(fig,name):
    for ext in ['png','svg']:fig.savefig(F/f'{name}.{ext}',dpi=220)
    plt.close(fig)
def broken(a,col):return a[col].mask(a.start_s.diff().gt(1))

# Full timeline makes lidar/pressure disagreement and the confirmed landing visible.
d=native[50];a=bins[bins.flight==50].copy();w=pd.read_csv(O/'flight_50_window_checks.csv')
fig,axs=plt.subplots(3,1,sharex=True,figsize=(8.2,6.2),gridspec_kw={'height_ratios':[2,1.25,1],'hspace':.1})
axs[0].plot(d.t,np.where(d.powered,d.field_nt,np.nan),c='#cccccc',lw=.35,label='Native calibrated samples')
axs[0].plot(a.t,broken(a,'mean_nt'),c='#0072B2',lw=.9,label='1 s scalar mean')
good=w[w.passes_relaxed_hover];axs[0].scatter((good.start_s+good.end_s)/2,good.mean_nt,s=32,marker='s',facecolors='none',edgecolors='#D55E00',label='Relaxed hover screen')
axs[0].set_title('Flight 50: field, vertical height and horizontal excursion',loc='left',pad=10);axs[0].set_ylabel('Total field (nT)');axs[0].legend(frameon=False,fontsize=7.5,ncol=2)
axs[1].plot(d.t,d.height_m,c='#999999',lw=.7,label='Projected lidar clearance')
axs[1].plot(d.t,d.pressure_delta_m,c='#D55E00',lw=.85,label='Pressure altitude above first launch')
axs[1].axhline(35,c='#999999',ls=':',lw=.7);axs[1].set_ylabel('Height / clearance (m)');axs[1].legend(frameon=False,fontsize=7.5)
axs[2].plot(d.t,np.where(d.powered,d.radius_m,np.nan),c='#009E73',lw=.85);axs[2].set_ylabel('GPS radius (m)');axs[2].set_xlabel('Time from recording start (s)')
for ax in axs:
    style(ax);ax.set_xlim(35,355);ax.axvspan(258,283,color='#999999',alpha=.12,lw=0)
fig.subplots_adjust(left=.12,right=.98,bottom=.1,top=.94);save(fig,'flight50_field_height_distance')

fig,ax=plt.subplots(figsize=(7.8,4.4))
for n,c in [(48,'#0072B2'),(49,'#D55E00')]:
    s=profile[profile.flight==n];ax.scatter(s.pressure_m,s.mean_nt,c=c,s=20,alpha=.65,label=f'Flight {n}: earlier recording')
for near,c,marker,label in [(True,'#009E73','^','Flight 50: within 5 m of launch'),(False,'#AA4499','s','Flight 50: farther from launch')]:
    s=profile[(profile.flight==50)&((profile.radius_m<=5) if near else (profile.radius_m>5))]
    ax.scatter(s.pressure_m,s.mean_nt,c=c,marker=marker,s=25,alpha=.8,label=label)
ax.set_title('Field versus pressure altitude: fixed calibration on all flights',loc='left',pad=10)
ax.set_xlabel('Pressure-altitude change from each preflight level (m)');ax.set_ylabel('Total field (nT)');ax.set_xlim(0,35);style(ax);ax.legend(frameon=False,fontsize=8)
fig.tight_layout(pad=1);save(fig,'flight50_height_comparison_48_49')

exc=pd.read_csv(O/'flight50_horizontal_excursion_all.csv');detail=pd.read_csv(O/'flight50_horizontal_height_stratum.csv');rad=pd.read_csv(O/'flight50_horizontal_radius_bins.csv')
fig,ax=plt.subplots(figsize=(6.6,5.2));powered=d.powered.to_numpy()
ax.plot(np.where(powered,d.right_m,np.nan),np.where(powered,d.forward_m,np.nan),c='#cccccc',lw=.65,zorder=1)
im=ax.scatter(exc.right_m,exc.forward_m,c=exc.mean_nt,cmap='viridis',s=23,zorder=3,edgecolors='none')
ax.scatter(0,0,marker='^',s=55,c='#222222',label='First takeoff');ax.set_aspect('equal',adjustable='datalim');ax.margins(.12)
ax.set_title('Flight 50: lower horizontal passes (pressure altitude <15 m)',loc='left',pad=10)
ax.set_xlabel('Right from first takeoff (m)');ax.set_ylabel('Forward from first takeoff (m)');style(ax);ax.legend(frameon=False,fontsize=8,loc='best');fig.colorbar(im,ax=ax,pad=.03,label='1 s mean field (nT)')
fig.tight_layout(pad=1);save(fig,'flight50_horizontal_gps')

band=int(detail.pressure_band_low_m.iloc[0]);fig,(ax,ah)=plt.subplots(2,1,sharex=True,figsize=(7.8,5),gridspec_kw={'height_ratios':[2,1],'hspace':.08})
norm=Normalize(detail.t.min(),detail.t.max());im=ax.scatter(detail.radius_m,detail.mean_nt,c=detail.t,cmap='viridis',norm=norm,s=26)
poor=detail[~detail.motion_ok_without_speed];ax.scatter(poor.radius_m,poor.mean_nt,marker='x',c='#555555',s=28,lw=.6,label='Fails 1 s attitude/current screen')
if len(rad):ax.errorbar(rad.radius_m,rad.mean_nt,yerr=rad.sd_of_1s_means_nt,c='#222222',fmt='o-',ms=3,lw=.8,capsize=2,label='2 m radial-bin mean ± SD')
ax.set_title(f'Flight 50 horizontal comparison: {band}–{band+1} m pressure-altitude band',loc='left',pad=10);ax.set_ylabel('Total field (nT)');ax.legend(frameon=False,fontsize=7.5,loc='best')
ah.scatter(detail.radius_m,detail.pressure_m,c=detail.t,cmap='viridis',norm=norm,s=20);ah.set_ylim(band-.05,band+1.05)
ah.set_ylabel('Pressure height (m)');ah.set_xlabel('GPS distance from first takeoff (m)')
for axis in [ax,ah]:style(axis)
fig.subplots_adjust(left=.12,right=.85,bottom=.12,top=.92);cax=fig.add_axes([.89,.18,.025,.67]);fig.colorbar(im,cax=cax,label='Recording time (s)');save(fig,'flight50_horizontal_field_distance')

# Map51 retains the actual path footprints and receiver uncertainty, not a fitted surface.
d=native[51];q=pd.read_csv(O/'flight51_screened_gps_values.csv')
assert len(q)>0
fig,ax=plt.subplots(figsize=(6.8,5.3));powered=d.powered.to_numpy()
ax.plot(np.where(powered,d.right_m,np.nan),np.where(powered,d.forward_m,np.nan),c='#cccccc',lw=.65)
norm=Normalize(np.floor(q.mean_nt.min()/10)*10,np.ceil(q.mean_nt.max()/10)*10)
for i,r in enumerate(q.itertuples()):
    s=d[d.t.between(r.start_s,r.end_s,inclusive='left')]
    ax.plot(s.right_m,s.forward_m,c=plt.colormaps['viridis'](norm(r.mean_nt)),lw=2.7,alpha=.8,zorder=3)
    marker='o' if r.map_tier in ['strict hover','relaxed hover'] else '^'
    ax.scatter(r.right_m,r.forward_m,c=[r.mean_nt],cmap='viridis',norm=norm,s=65,marker=marker,edgecolors='#222222',lw=.7,zorder=5)
    ax.add_patch(plt.Circle((r.right_m,r.forward_m),r.hacc_m,fill=False,ls=':',lw=.7,color='#777777'))
    offsets=[(8,10),(8,-22),(-48,12)];dx,dy=offsets[i%3]
    ax.annotate(f'{r.point_id}: {r.lidar_m:.1f} m',(r.right_m,r.forward_m),xytext=(dx,dy),textcoords='offset points',fontsize=8)
ax.scatter(0,0,marker='^',s=40,c='#222222');ax.set_aspect('equal',adjustable='datalim');ax.margins(.18)
ax.set_title('Flight 51: GPS averages with high within-window variation',loc='left',pad=10)
ax.set_xlabel('Right from takeoff (m)');ax.set_ylabel('Forward from takeoff (m)');style(ax)
legend=[Line2D([],[],marker='o',color='none',markerfacecolor='#bbbbbb',markeredgecolor='#222222',label='Relaxed motion hover'),Line2D([],[],marker='^',color='none',markerfacecolor='#bbbbbb',markeredgecolor='#222222',label='Moving path average')]
ax.legend(handles=legend,frameon=False,fontsize=7.5,loc='best')
fig.colorbar(plt.cm.ScalarMappable(norm=norm,cmap='viridis'),ax=ax,pad=.03,label='2 s mean field (nT)');fig.tight_layout(pad=1);save(fig,'flight51_screened_gps_map')

fig,axs=plt.subplots(len(q),1,figsize=(7.6,2.05*len(q)),squeeze=False)
for ax,r in zip(axs[:,0],q.itertuples()):
    s=d[d.t.between(r.start_s,r.end_s,inclusive='left')]
    ax.plot(s.t,s.field_nt,'o-',c='#0072B2',ms=2.2,lw=.65);ax.axhline(r.mean_nt,c='#999999',ls='--',lw=.7)
    ax.set_title(f'{r.point_id}: {r.start_s:.0f}–{r.end_s:.0f} s, SD {r.sd_nt:.0f} nT; change between halves {r.change_between_1s_halves_nt:+.0f} nT',loc='left',fontsize=9)
    ax.set_xlim(r.start_s,r.end_s);ax.set_ylabel('Field (nT)');style(ax)
axs[-1,0].set_xlabel('Time from recording start (s)');fig.tight_layout(pad=1);save(fig,'flight51_candidate_stability')

a=bins[bins.flight==51];fig,(ax,ah)=plt.subplots(2,1,sharex=True,figsize=(8,4.8),gridspec_kw={'height_ratios':[2,1],'hspace':.08})
ax.plot(d.t,np.where(d.powered,d.field_nt,np.nan),c='#cccccc',lw=.4)
ax.plot(a.t,broken(a,'mean_nt'),c='#0072B2',lw=.8,label='1 s scalar mean')
for r in q.itertuples():ax.axvspan(r.start_s,r.end_s,color='#E69F00',alpha=.15,lw=0)
ax.set_title('Flight 51: magnetic field and height; shaded mapped intervals',loc='left',pad=10);ax.set_ylabel('Field (nT)');ax.legend(frameon=False,fontsize=8)
ah.plot(d.t,d.height_m,c='#999999',lw=.7,label='Projected lidar');ah.plot(d.t,d.pressure_delta_m,c='#D55E00',lw=.8,label='Pressure altitude');ah.set_ylabel('Height (m)');ah.set_xlabel('Time from recording start (s)');ah.legend(frameon=False,fontsize=8)
for axis in [ax,ah]:axis.set_xlim(30,128);style(axis)
fig.subplots_adjust(left=.12,right=.98,bottom=.12,top=.92);save(fig,'flight51_field_height')
print('Rendered seven individual PNG/SVG figures. No field interpolation or altitude correction.')
