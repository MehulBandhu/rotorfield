"""Aligned Flight37 field/height plots and quiet-hover close-ups."""
import json
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from analyze import ROOT,OUT,apply


def main():
    d=pd.read_csv(OUT/'flight_37_disjoint_pairs.csv')
    q=pd.read_csv(OUT/'quiet_totals.csv');q=q[q.flight==37]
    w=np.array(json.loads((OUT/'models.json').read_text())['ellipsoid']['parameters'])
    d['corrected_ut']=apply(d[['bx_ut','by_ut','bz_ut']].to_numpy(),w,'ellipsoid')
    md=json.loads((ROOT/'input/flight_0037/mag_aligned.json').read_text())
    h=pd.read_csv(ROOT/'input/flight_0037/mav/DISTANCE_SENSOR.csv')
    t0=float(d.t_mono.iloc[0]-d.t.iloc[0]);h['t']=h.t_mono-t0-md['delivery_delay_s']
    valid=h.current_distance.between(h.min_distance,h.max_distance)&(h.orientation==25)
    h['height_m']=np.where(valid,h.current_distance/100,np.nan)
    fig,ax=plt.subplots(2,1,figsize=(13,6),sharex=True,layout='constrained')
    ax[0].plot(d.t,d.corrected_ut,color='#286a98',lw=.7)
    ax[1].plot(h.t,h.height_m,color='#a87535',lw=.7)
    for axis in ax:
        for r in q.itertuples():axis.axvspan(r.start_s,r.end_s,color='#71ab82',alpha=.3)
        axis.grid(alpha=.2);axis.set_xlim(0,d.t.max())
    ax[0].set(ylabel='Corrected total field (µT)',title='Flight 37 — corrected field aligned with valid lidar height')
    ax[1].set(ylabel='Valid lidar range (m)',xlabel='Time from recording start (s)')
    ax[0].plot([],[],lw=7,color='#71ab82',alpha=.4,label='Previously selected quiet intervals');ax[0].legend()
    fig.savefig(OUT/'flight_37_field_altitude_overview.png',dpi=160);plt.close(fig)
    groups=[(72,82,'Hover near 2.08 m'),(84,102,'Hover near 3.41–3.42 m'),(122,132,'Hover near 1.40 m'),(216,230,'Hover near 1.28–1.30 m')]
    fig=plt.figure(figsize=(14,11),layout='constrained');outer=fig.add_gridspec(2,2)
    for i,(a,b,title) in enumerate(groups):
        grid=outer[i//2,i%2].subgridspec(2,1,height_ratios=[2.2,1],hspace=.05)
        field=fig.add_subplot(grid[0]);height=fig.add_subplot(grid[1],sharex=field)
        segment=d[d.t.between(a,b)];hs=h[h.t.between(a,b)];qs=q[q.start_s.between(a,b)]
        field.plot(segment.t,segment.corrected_ut,color='#286a98',lw=.85)
        height.plot(hs.t,hs.height_m,color='#a87535',lw=.85)
        field.set_title(title);field.set_ylabel('Corrected |B| (µT)');height.set(ylabel='Lidar (m)',xlabel='Recording time (s)')
        labels=[]
        for r in qs.itertuples():
            for axis in [field,height]:axis.axvspan(r.start_s,r.end_s,color='#71ab82',alpha=.2)
            field.plot([r.start_s,r.end_s],[r.corrected_mean_ut]*2,color='#254d35',lw=1.8)
            labels.append(f'{int(r.start_s)}–{int(r.end_s)} s: {r.corrected_mean_ut:.3f} µT; SD {r.corrected_sd_ut*1000:.0f} nT')
            s=d[d.t.between(r.start_s,r.end_s,inclusive='left')]
            assert np.isclose(s.corrected_ut.mean(),r.corrected_mean_ut)
        field.text(.02,.97,'\n'.join(labels),transform=field.transAxes,va='top',fontsize=9,bbox=dict(facecolor='white',alpha=.9,edgecolor='none'))
        lo,hi=field.get_ylim();field.set_ylim(lo,hi+(hi-lo)*.32)
        for axis in [field,height]:axis.set_xlim(a,b);axis.grid(alpha=.2)
        plt.setp(field.get_xticklabels(),visible=False)
    fig.suptitle('Flight 37 — quiet-hover close-ups: corrected field and synchronized height',fontsize=16)
    fig.supxlabel('Green = selected quiet intervals. Dark lines = interval mean. SD describes variability, not absolute calibration accuracy.',fontsize=10)
    fig.savefig(OUT/'flight_37_quiet_hover_zooms.png',dpi=160);plt.close(fig)
    h[['t','height_m']].to_csv(OUT/'flight_37_valid_height.csv',index=False)
    print('Saved overview, four paired close-ups, and valid-height CSV; quiet means verified against native corrected samples.')

if __name__=='__main__':main()
