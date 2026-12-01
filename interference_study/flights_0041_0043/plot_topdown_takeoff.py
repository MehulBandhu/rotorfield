"""Rotate all GPS positions together into Flight41's initial facing direction."""
from pathlib import Path
import hashlib,json,zipfile
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.colors import Normalize
from matplotlib.lines import Line2D
from matplotlib.ticker import ScalarFormatter

ROOT=Path(__file__).resolve().parent
OUT=ROOT/'results/gps_comparison'
W=pd.read_csv(OUT/'selected_windows.csv')
M=pd.read_csv(OUT/'geometry_matched_pairs.csv')
S=json.loads((OUT/'summary.json').read_text())
D={n:pd.read_csv(ROOT/f'results/flight_{n}_native.csv') for n in [41,42,43]}
MARK={41:'o',42:'s',43:'^'}
COL={41:'#287ab0',42:'#d18122',43:'#8752a5'}
takeoff={}
for n,d in D.items():
    start=json.loads((ROOT/f'results/flight_{n}_summary.json').read_text())['airborne_span_s'][0]
    # Stable ground interval before the takeoff transient, not GPS course at rest.
    ground=d[(d.t>=start-8)&(d.t<start-3)]
    assert len(ground)>100 and ground.discharge_a.median()<2
    yaw=np.angle(np.mean(np.exp(1j*ground.yaw.dropna())))
    takeoff[n]=dict(start_s=start-8,end_s=start-3,latitude=float(ground.latitude.median()),
        longitude=float(ground.longitude.median()),logged_yaw_deg=float(np.degrees(yaw)%360))
lat0=takeoff[41]['latitude'];lon0=takeoff[41]['longitude'];psi=np.radians(takeoff[41]['logged_yaw_deg'])
def rotate(east,north):
    return east*np.cos(psi)-north*np.sin(psi),east*np.sin(psi)+north*np.cos(psi)
def project(lat,lon):
    east=(lon-lon0)*111319.49*np.cos(np.radians(lat0));north=(lat-lat0)*111319.49
    return rotate(east,north)
W['right_m'],W['forward_m']=project(W.latitude,W.longitude)
W.to_csv(OUT/'selected_windows_takeoff_frame.csv',index=False)
high={}
for n,d in D.items():
    d['right_m'],d['forward_m']=project(d.latitude,d.longitude)
    high[n]=d[d.height_qualified_airborne&(d.height_m>=2)&d[['right_m','forward_m']].notna().all(axis=1)]
allhigh=pd.concat(high.values())
norm=Normalize(allhigh.corrected_total_nt.min(),allhigh.corrected_total_nt.max())
cmap=plt.colormaps['viridis']
fig,axs=plt.subplots(1,2,figsize=(14,7),gridspec_kw={'width_ratios':[1.4,1]})
fig.subplots_adjust(left=.065,right=.90,bottom=.19,top=.83,wspace=.27)
ax=axs[0]
for n in [41,42,43]:
    h=high[n];w=W[W.flight==n]
    ax.scatter(h.right_m,h.forward_m,c=COL[n],s=2,alpha=.1,rasterized=True)
    ax.scatter(w.right_m,w.forward_m,c=w.mean_nt,norm=norm,cmap=cmap,marker=MARK[n],s=75,edgecolors='black',linewidths=.7,zorder=5)
    tx,ty=project(takeoff[n]['latitude'],takeoff[n]['longitude'])
    ax.scatter(tx,ty,marker='x',c=COL[n],s=60,zorder=6)
    ax.annotate(f'{n} takeoff',(tx,ty),xytext=(7,-14),textcoords='offset points',fontsize=9,color=COL[n])
    angle=np.radians(takeoff[n]['logged_yaw_deg'])-psi
    ax.annotate('',xy=(tx+.65*np.sin(angle),ty+.65*np.cos(angle)),xytext=(tx,ty),arrowprops=dict(arrowstyle='->',color=COL[n],lw=1.8))
strict=W[W.original_strict]
ax.scatter(strict.right_m,strict.forward_m,marker='*',facecolors='none',edgecolors='red',s=260,linewidths=1.5,zorder=8)
handles=[Line2D([],[],marker=MARK[n],color='none',markerfacecolor=COL[n],markeredgecolor='black',label=f'Flight {n}',markersize=8) for n in [41,42,43]]
ax.legend(handles=handles,loc='upper right',fontsize=9)
ax.set(title='All three flights in the SAME takeoff-facing frame',xlabel='Left ←     sideways from Flight41 takeoff (m)     → Right',ylabel='Behind ←     forward from Flight41 takeoff (m)     → Ahead')
ax.set_aspect('equal',adjustable='box');ax.grid(alpha=.22)
ax.axhline(0,c='#888',lw=.6);ax.axvline(0,c='#888',lw=.6)
ids=set(M['first'])|set(M['second']);mw=W[W.window_id.isin(ids)]
ax=axs[1]
for r in mw.itertuples():
    ax.add_patch(plt.Circle((r.right_m,r.forward_m),r.gps_hacc_m,fill=False,color=COL[r.flight],ls='--',lw=.8,alpha=.45))
for r in M.itertuples():
    x=W[W.window_id==r.first].iloc[0];y=W[W.window_id==r.second].iloc[0]
    ax.plot([x.right_m,y.right_m],[x.forward_m,y.forward_m],c='#777',lw=.8,zorder=1)
for r in mw.itertuples():
    ax.scatter(r.right_m,r.forward_m,c=[cmap(norm(r.mean_nt))],marker=MARK[r.flight],s=110,edgecolors='black',zorder=5)
    offset=(12,25) if r.flight==41 else (-105,{'F42_112':-42,'F42_114':-5,'F42_116':-75}[r.window_id])
    ax.annotate(f'F{r.flight} {r.start_s:.0f}–{r.end_s:.0f} s\n{r.height_m:.2f} m · {r.mean_nt:,.0f} nT',(r.right_m,r.forward_m),xytext=offset,textcoords='offset points',fontsize=9,
        arrowprops=dict(arrowstyle='-',color='#888',lw=.6),bbox=dict(facecolor='white',alpha=.8,edgecolor='none',pad=2))
center=mw[['right_m','forward_m']].mean()
ax.set(xlim=(center.right_m-1.75,center.right_m+1.75),ylim=(center.forward_m-1.75,center.forward_m+1.75),
    title='Nearby pairings: Flights41 and42 only',xlabel='Sideways (m)',ylabel='Forward (m)')
ax.set_aspect('equal',adjustable='box');ax.grid(alpha=.22)
cb=fig.colorbar(plt.cm.ScalarMappable(norm=norm,cmap=cmap),cax=fig.add_axes([.93,.27,.012,.45]))
cb.set_label('Corrected total field (nT)');cb.formatter=ScalarFormatter(useOffset=False);cb.update_ticks()
fig.suptitle('Looking down from above · FRONT at the top · YOU behind the drone at the bottom',fontsize=16,y=.97)
fig.text(.5,.90,'Large markers: selected 2 s means. Faint points: high-flight context. Red outlined star: original strict test.',ha='center',fontsize=10)
fig.text(.5,.12,f'One common rotation: Flight41 ground heading {np.degrees(psi):.2f}° from the flight-controller log. Each flight keeps its GPS offset.',ha='center',fontsize=10)
fig.text(.5,.065,'Dashed circles: receiver-reported horizontal uncertainty, not certified confidence bounds. Observer position is schematic.\nHeading-to-geographic-north alignment and the GPS-to-magnetometer lever arm were not independently surveyed.',ha='center',fontsize=9)
for suffix in ['png','svg']:fig.savefig(OUT/f'topdown_takeoff_facing.{suffix}',dpi=160,bbox_inches='tight')
plt.close(fig)

# A single rigid rotation preserves matches, unlike separate per-flight recentering.
assert np.allclose(project(lat0,lon0),(0,0),atol=1e-10)
assert np.allclose(rotate(np.sin(psi),np.cos(psi)),(0,1),atol=1e-12)
for r in M.itertuples():
    x=W[W.window_id==r.first].iloc[0];y=W[W.window_id==r.second].iloc[0]
    assert abs(np.hypot(x.right_m-y.right_m,x.forward_m-y.forward_m)-r.distance_xy_m)<1e-6
details=dict(reference_flight=41,origin_latitude=lat0,origin_longitude=lon0,heading_deg=float(np.degrees(psi)),
    initial_ground_intervals=takeoff,rotation='right=E*cos(yaw)-N*sin(yaw); forward=E*sin(yaw)+N*cos(yaw)',
    common_frame_for_all_flights=True,source_selected_windows_sha256=hashlib.sha256((OUT/'selected_windows.csv').read_bytes()).hexdigest(),
    unverified='Logged yaw alignment with geographic north; observer exact position; GPS/magnetometer lever arm.')
(OUT/'topdown_frame.json').write_text(json.dumps(details,indent=2))
rows=''.join(f'<tr><td>41: 186–188 s</td><td>42: {W.loc[W.window_id==r.second,"start_s"].iloc[0]:.0f}–{W.loc[W.window_id==r.second,"end_s"].iloc[0]:.0f} s</td><td>{r.distance_xy_m:.2f}</td><td>{r.height_difference_m:.3f}</td><td>{r.delta_b_minus_a_nt:+.1f}</td></tr>' for r in M.itertuples())
section=f'''<section id="topdown"><h2>Top-down view from behind the drone</h2>
<p>Top = Flight41 initial nose direction; bottom = behind the drone. One shared rotation and one GPS origin preserve the measured offsets between flights. This is based on logged ground yaw, not a surveyed heading.</p>
<a href="topdown_takeoff_facing.svg"><img src="topdown_takeoff_facing.png" alt="Top-down flights viewed from behind the drone"></a>
<p>Matching compared all 173 cross-flight pairs of the 26 selected two-second windows: 85 pairs for41/42, 68 for41/43 and20 for42/43. A pair passes the geometry screen only when its median GPS positions are within1m horizontally and its median projected lidar heights differ by at most0.25m. Magnetic values did not enter selection or matching. No flight offsets were fitted.</p>
<table><tr><th>Reference</th><th>Compared window</th><th>Horizontal separation(m)</th><th>Height difference(m)</th><th>Flight42 − Flight41(nT)</th></tr>{rows}</table>
<p>These three pairs all reuse one Flight41 window and pass relaxed criteria only. No strict cross-flight repeats and no three-flight geometry matches were found. A1m matching threshold does not mean1m positioning accuracy: reported horizontal uncertainty is roughly1.2–1.3m at these windows.</p>
<p><a href="selected_windows_takeoff_frame.csv">Rotated coordinates</a> · <a href="topdown_frame.json">Frame definition</a></p></section>'''
p=OUT/'index.html';text=p.read_text()
if '<section id="topdown">' in text:
    start=text.index('<section id="topdown">');end=text.index('</section>',start)+len('</section>');text=text[:start]+text[end:]
text=text.replace('<h2>Every selected window</h2>',section+'<h2>Every selected window</h2>')
p.write_text(text)
with zipfile.ZipFile(OUT/'gps_comparison.zip','w',zipfile.ZIP_DEFLATED) as z:
    for f in sorted(OUT.iterdir()):
        if f.is_file() and f.suffix!='.zip':z.write(f,f.name)
    for f in ['compare_gps_windows.py','plot_topdown_takeoff.py']:z.write(ROOT/f,f)
print(json.dumps(details,indent=2));print('PASS: forward-up orientation, common origin, pair-distance invariance')
