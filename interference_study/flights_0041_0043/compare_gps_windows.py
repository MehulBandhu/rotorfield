"""Common-coordinate plots and motion-selected, unrefitted cross-flight checks."""
from pathlib import Path
import hashlib, itertools, json, zipfile
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.colors import Normalize
from matplotlib.ticker import ScalarFormatter
import analyze as a

ROOT = Path(__file__).resolve().parent
OUT = ROOT / 'results/gps_comparison'
OUT.mkdir(exist_ok=True)
FLIGHTS = [41, 42, 43]
COLORS = {41:'#287ab0',42:'#d18122',43:'#8752a5'}
MARKERS = {41:'o',42:'s',43:'^'}
RULES = dict(window_s=2,minimum_native_pairs=65,minimum_height_p10_m=2,
    maximum_gyro_rms_deg_s=20,maximum_roll_pitch_sd_deg=2.5,maximum_yaw_sd_deg=3,
    maximum_current_sd_a=.8,minimum_range_valid_fraction=.9,maximum_height_p90_p10_m=.2,
    maximum_median_gps_speed_m_s=.35,maximum_gps_hacc_p90_m=2,
    maximum_reported_horizontal_span_m=1,minimum_finite_fraction=.95,
    maximum_native_gap_s=.1,minimum_fresh_gps_fixes=8,
    match_horizontal_m=1,match_height_m=.25)
# Lock these rules before examining field agreement; no magnetic values enter selection.
(OUT/'selection_rules.json').write_text(json.dumps(RULES,indent=2))
D = {n:pd.read_csv(ROOT/f'results/flight_{n}_native.csv') for n in FLIGHTS}
high0 = D[41].loc[D[41].height_qualified_airborne & (D[41].height_m>=2)]
lat0, lon0 = high0[['latitude','longitude']].median()

def coordinates(lat,lon):
    return (np.asarray(lon)-lon0)*111319.49*np.cos(np.radians(lat0)), (np.asarray(lat)-lat0)*111319.49

assert np.allclose(coordinates(lat0,lon0),[0,0])
assert coordinates(lat0,lon0+.00001)[0]>0 and coordinates(lat0+.00001,lon0)[1]>0
high, selected, checks, provenance = {}, [], [], {}
for n,d in D.items():
    d['common_east_m'],d['common_north_m'] = coordinates(d.latitude,d.longitude)
    hi = d.height_qualified_airborne & (d.height_m>=2) & d[['latitude','longitude','height_m']].notna().all(axis=1)
    high[n] = d[hi].copy()
    high[n].to_csv(OUT/f'flight_{n}_all_high_native.csv',index=False)
    source = ROOT/f'results/flight_{n}_native.csv'
    provenance[n] = dict(source=str(source),sha256=hashlib.sha256(source.read_bytes()).hexdigest())
    selection = pd.read_csv(ROOT/f'results/flight_{n}_quiet_selection.csv')
    mapped,_ = a.clock_fit(ROOT/f'input/flight_{n:04}')
    gps = mapped(a.read(ROOT/f'input/flight_{n:04}','GPS_RAW_INT')).drop_duplicates('time_usec')
    gps['t'] = gps.sample_t_mono-d.t_mono.iloc[0]
    for r in selection.itertuples():
        s = d[(d.t>=r.start_s)&(d.t<r.end_s)]
        if len(s)<2: continue
        finite = s[['roll','pitch','yaw','discharge_a','gyro_norm_deg_s','latitude','longitude','height_m','gps_hacc_m','gps_speed_m_s']].notna().all(axis=1)
        xy = s[['common_east_m','common_north_m']].dropna().to_numpy()
        span = float(np.max(np.linalg.norm(xy[:,None]-xy[None,:],axis=2))) if len(xy) else np.inf
        gf = gps[(gps.t>=r.start_s)&(gps.t<r.end_s)&(gps.fix_type>=3)&gps.h_acc.between(10,2000)]
        conditions = dict(sample_count=len(s)>=65,finite_coverage=finite.mean()>=.95,
            native_gaps=s.t.diff().max()<=.1,airborne=(s.armed==1).all() and (s.discharge_a>12).all(),
            high=s.height_m.quantile(.1)>=2,range_coverage=r.range_valid_fraction>=.9,
            gyro=r.gyro_rms_deg_s<=20,roll=r.roll_sd_deg<=2.5,pitch=r.pitch_sd_deg<=2.5,
            yaw=r.yaw_sd_deg<=3,current=r.current_sd_a<=.8,height_variation=r.height_p90_p10_m<=.2,
            speed=r.gps_speed_m_s<=.35,gps_accuracy=s.gps_hacc_m.quantile(.9)<=2,
            gps_span=span<=1,fresh_gps_fixes=len(gf)>=8)
        accepted = all(conditions.values())
        checks.append(dict(flight=n,start_s=r.start_s,end_s=r.end_s,exploratory=accepted,
            original_strict=bool(r.accepted),failed='; '.join(k for k,v in conditions.items() if not v),
            gps_span_m=span,fresh_gps_fix_count=len(gf),**{k:bool(v) for k,v in conditions.items()}))
        if not accepted:continue
        v = s.corrected_total_nt.to_numpy()
        low,upper = a.block_mean_interval(v,n*1000+int(r.start_s))
        selected.append(dict(flight=n,start_s=r.start_s,end_s=r.end_s,n=len(s),
            original_strict=bool(r.accepted),latitude=s.latitude.median(),longitude=s.longitude.median(),
            east_m=s.common_east_m.median(),north_m=s.common_north_m.median(),height_m=s.height_m.median(),
            height_p90_p10_m=r.height_p90_p10_m,gps_span_m=span,gps_hacc_m=s.gps_hacc_m.median(),
            gps_speed_m_s=r.gps_speed_m_s,gyro_rms_deg_s=r.gyro_rms_deg_s,
            roll_sd_deg=r.roll_sd_deg,pitch_sd_deg=r.pitch_sd_deg,yaw_sd_deg=r.yaw_sd_deg,current_sd_a=r.current_sd_a,
            mean_nt=v.mean(),sd_nt=v.std(ddof=1),min_nt=v.min(),max_nt=v.max(),
            local_mean_low_nt=low,local_mean_high_nt=upper))
W = pd.DataFrame(selected).sort_values(['flight','start_s']).reset_index(drop=True)
W.insert(0,'window_id',[f'F{r.flight}_{r.start_s:.0f}' for r in W.itertuples()])
W.to_csv(OUT/'selected_windows.csv',index=False)
pd.DataFrame(checks).to_csv(OUT/'all_window_selection_checks.csv',index=False)

# Shared calibration draws retain cross-flight calibration correlation.
boot=np.load(a.CAL/'bootstrap_parameters.npz')
calmeans=[]
for r in W.itertuples():
    s=D[r.flight];v=s.loc[(s.t>=r.start_s)&(s.t<r.end_s),['bx_ut','by_ut','bz_ut']].to_numpy()
    calmeans.append(np.array([a.apply(v,p).mean() for p in boot['parameters']]))
calmeans=np.array(calmeans)
pairs=[]
for i,j in itertools.combinations(range(len(W)),2):
    x,y=W.iloc[i],W.iloc[j]
    if x.flight==y.flight:continue
    distance=float(np.hypot(x.east_m-y.east_m,x.north_m-y.north_m));dh=abs(x.height_m-y.height_m)
    delta=y.mean_nt-x.mean_nt
    ci=[np.percentile((calmeans[j]-calmeans[i])[boot['block_seconds']==b],[2.5,97.5]) for b in [6,12]]
    pairs.append(dict(first=x.window_id,second=y.window_id,flight_a=int(x.flight),flight_b=int(y.flight),
        distance_xy_m=distance,height_difference_m=dh,delta_b_minus_a_nt=delta,
        passes_geometry=distance<=1 and dh<=.25,
        local_difference_low_nt=y.local_mean_low_nt-x.local_mean_high_nt,
        local_difference_high_nt=y.local_mean_high_nt-x.local_mean_low_nt,
        shared_calibration_delta_low_nt=min(z[0] for z in ci),shared_calibration_delta_high_nt=max(z[1] for z in ci)))
P=pd.DataFrame(pairs)
P.to_csv(OUT/'all_cross_flight_pairs.csv',index=False)
P[P.passes_geometry].to_csv(OUT/'geometry_matched_pairs.csv',index=False)
triples=[]
for ids in itertools.product(*[W.index[W.flight==n] for n in FLIGHTS]):
    t=W.loc[list(ids)];xy=t[['east_m','north_m']].to_numpy()
    if np.max(np.linalg.norm(xy[:,None]-xy[None,:],axis=2))<=1 and t.height_m.max()-t.height_m.min()<=.25:
        triples.append(t.window_id.tolist())

all_high=pd.concat(high.values());vmin=all_high.corrected_total_nt.min();vmax=all_high.corrected_total_nt.max()
norm=Normalize(vmin,vmax);cmap=plt.colormaps['viridis']
plt.rcParams.update({'font.size':10,'axes.titlesize':11,'figure.facecolor':'white'})
def save(fig,name):
    fig.savefig(OUT/f'{name}.png',dpi=150,bbox_inches='tight')
    fig.savefig(OUT/f'{name}.svg',bbox_inches='tight');plt.close(fig)
def plain(ax):
    ax.ticklabel_format(style='plain',useOffset=False);ax.grid(alpha=.2)
xlim=(all_high.common_east_m.min()-.7,all_high.common_east_m.max()+.7)
ylim=(all_high.common_north_m.min()-.7,all_high.common_north_m.max()+.7)
zlim=(0,6.6)

fig=plt.figure(figsize=(16,6.4));axes=[]
for k,n in enumerate(FLIGHTS):
    ax=fig.add_subplot(1,3,k+1,projection='3d');axes.append(ax);h=high[n];w=W[W.flight==n]
    ax.scatter(h.common_east_m,h.common_north_m,h.height_m,c=h.corrected_total_nt,cmap=cmap,norm=norm,s=2,alpha=.32,rasterized=True)
    ax.scatter(h.common_east_m,h.common_north_m,np.zeros(len(h)),color='#b7bdc4',s=1,alpha=.1)
    ax.scatter(w.east_m,w.north_m,w.height_m,c=w.mean_nt,cmap=cmap,norm=norm,s=70,marker=MARKERS[n],edgecolors='black',linewidths=.8,depthshade=False)
    for r in w.itertuples():ax.plot([r.east_m,r.east_m],[r.north_m,r.north_m],[0,r.height_m],color=COLORS[n],alpha=.25,lw=.7)
    strict=w[w.original_strict]
    if len(strict):ax.scatter(strict.east_m,strict.north_m,strict.height_m,marker='*',c='red',s=160,depthshade=False)
    ax.set(xlim=xlim,ylim=ylim,zlim=zlim,xlabel='East (m)',ylabel='North (m)',zlabel='Height above local ground (m)',
        title=f'Flight {n}: {len(w)} exploratory windows\n{int(w.original_strict.sum())} pass original strict test')
    ax.view_init(elev=24,azim=-58);ax.set_box_aspect((xlim[1]-xlim[0],ylim[1]-ylim[0],6.6))
fig.subplots_adjust(left=.02,right=.9,top=.84,bottom=.12,wspace=.04)
cb=fig.colorbar(plt.cm.ScalarMappable(norm=norm,cmap=cmap),cax=fig.add_axes([.93,.23,.012,.48]));cb.set_label('Corrected field (nT)');cb.formatter=ScalarFormatter(useOffset=False);cb.update_ticks()
fig.suptitle('Flights 41–43 · GPS on one horizontal plane, lidar height above it',fontsize=16,y=.98)
fig.text(.5,.91,'Small points: all valid powered readings ≥2 m. Large symbols: motion-selected 2 s means. Red star: original strict test.',ha='center',fontsize=10)
fig.text(.5,.015,f'Common origin {lat0:.7f}° N, {lon0:.7f}° E · GPS positions, not surveyed sensor locations · same axes and colour scale',ha='center',fontsize=9)
save(fig,'three_flights_3d')

fig,axs=plt.subplots(1,2,figsize=(13,6),layout='constrained')
for n in FLIGHTS:
    h=high[n];w=W[W.flight==n]
    axs[0].scatter(h.common_east_m,h.common_north_m,color=COLORS[n],s=2,alpha=.15)
    axs[0].scatter(w.east_m,w.north_m,color=COLORS[n],s=50,marker=MARKERS[n],label=f'Flight {n}')
    if len(w):
        e,no=w[['east_m','north_m']].median();r=w.gps_hacc_m.median()
        axs[0].add_patch(plt.Circle((e,no),r,fill=False,color=COLORS[n],ls='--',alpha=.7))
    axs[1].errorbar(w.height_m,w.mean_nt,yerr=w.sd_nt,fmt=MARKERS[n],c=COLORS[n],capsize=3,ms=6,label=f'Flight {n}',alpha=.9)
axs[0].set(xlabel='East from common origin (m)',ylabel='North from common origin (m)',title='GPS footprint · large markers = selected windows')
axs[0].set_aspect('equal',adjustable='box');axs[0].legend();axs[0].grid(alpha=.25)
axs[1].set(xlabel='Height above local ground (m)',ylabel='Corrected total field (nT)',title='Selected window means ± within-window SD')
axs[1].legend();axs[1].ticklabel_format(axis='y',style='plain',useOffset=False);axs[1].grid(alpha=.25)
fig.suptitle('Position uncertainty and height matter when comparing the readings',fontsize=15)
fig.supxlabel('Dashed circles: median receiver-reported horizontal uncertainty, not certified confidence bounds. SD bars are not absolute accuracy.',fontsize=9)
save(fig,'gps_and_height_comparison')

fig,axs=plt.subplots(1,3,figsize=(14,4.8),layout='constrained')
nearest=[]
for ax,(n,m) in zip(axs,itertools.combinations(FLIGHTS,2)):
    p=P[(P.flight_a==n)&(P.flight_b==m)]
    sc=ax.scatter(p.distance_xy_m,p.height_difference_m,c=abs(p.delta_b_minus_a_nt),cmap='magma',vmin=0,vmax=500,s=25)
    ax.axvspan(0,1,ymin=0,ymax=1,color='#72a976',alpha=.08)
    ax.axvline(1,c='#356d3b',ls='--');ax.axhline(.25,c='#356d3b',ls='--')
    ax.set(xlabel='Reported horizontal separation (m)',ylabel='Height difference (m)',title=f'{n} vs {m}: {int(p.passes_geometry.sum())} geometry matches',xlim=(0,max(2,p.distance_xy_m.max()+.3)),ylim=(0,max(.7,p.height_difference_m.max()+.2)))
    ax.grid(alpha=.2)
    if len(p):
        nearest.append(p.loc[(p.distance_xy_m**2+p.height_difference_m**2).idxmin()].to_dict())
fig.colorbar(sc,ax=axs,label='Absolute field difference (nT)',shrink=.75)
fig.suptitle('Every cross-flight pair of selected windows · no selection by field agreement',fontsize=14)
fig.supxlabel('Geometry match requires horizontal distance ≤1 m AND height difference ≤0.25 m. GPS uncertainty still prevents proving a common point.',fontsize=9)
save(fig,'cross_flight_geometry')

matched=P[P.passes_geometry]
matched_ids=set(matched['first'])|set(matched['second'])
if matched_ids:
    mw=W[W.window_id.isin(matched_ids)]
    fig,axs=plt.subplots(1,2,figsize=(13,5),layout='constrained')
    for r in mw.itertuples():
        s=D[r.flight];s=s[(s.t>=r.start_s)&(s.t<r.end_s)]
        axs[0].plot(s.t-r.start_s,s.corrected_total_nt,'.-',ms=2,lw=.7,label=f'Flight {r.flight}: {r.start_s:.0f}–{r.end_s:.0f} s · {r.height_m:.2f} m')
    axs[0].set(xlabel='Time within window (s)',ylabel='Corrected field (nT)',title='Every geometry-matched native trace')
    axs[0].legend(fontsize=8);axs[0].grid(alpha=.2);axs[0].ticklabel_format(axis='y',style='plain',useOffset=False)
    for i,r in enumerate(mw.itertuples()):
        axs[1].errorbar(r.mean_nt,i,xerr=r.sd_nt,fmt=MARKERS[r.flight],c=COLORS[r.flight],capsize=4,ms=7)
        axs[1].annotate(f'{r.mean_nt:,.0f} ± {r.sd_nt:.0f} nT',(r.mean_nt,i),xytext=(0,13),textcoords='offset points',ha='center',fontsize=9)
    axs[1].set_yticks(range(len(mw)),[f'F{r.flight} · {r.start_s:.0f}–{r.end_s:.0f} s' for r in mw.itertuples()])
    axs[1].set(xlabel='Corrected field (nT)',title='Window means ± native-reading SD',ylim=(-.6,len(mw)-.3))
    axs[1].ticklabel_format(axis='x',style='plain',useOffset=False);axs[1].grid(alpha=.2)
    fig.suptitle('Closest repeat comparison: Flights 41 and 42 around 2.6–2.7 m',fontsize=15)
    fig.supxlabel('Three pairings reuse the same Flight41 window; they are not three independent repeats. These windows pass relaxed criteria only.',fontsize=9)
    save(fig,'matched_readings')

# Every selected native trace is shown, not just the most attractive readings.
for n in FLIGHTS:
    w=W[W.flight==n];nr=int(np.ceil(len(w)/3));fig,axes=plt.subplots(nr,3,figsize=(14,2.8*nr),squeeze=False)
    fig.subplots_adjust(left=.065,right=.985,bottom=.07,top=.89,hspace=.65,wspace=.3)
    for ax,r in zip(axes.flat,w.itertuples()):
        s=D[n];s=s[(s.t>=r.start_s)&(s.t<r.end_s)]
        ax.plot(s.t,s.corrected_total_nt,'.-',c=COLORS[n],lw=.5,ms=2)
        ax.axhline(r.mean_nt,color='#777',ls='--',lw=.6)
        ax.set(title=f'{r.start_s:.0f}–{r.end_s:.0f} s · {r.height_m:.2f} m\n{r.mean_nt:,.0f} nT · SD {r.sd_nt:.0f} nT',xlabel='Recording time (s)',ylabel='Field (nT)')
        ax.ticklabel_format(axis='y',style='plain',useOffset=False);ax.tick_params(labelsize=8);ax.grid(alpha=.2)
    for ax in list(axes.flat)[len(w):]:ax.set_visible(False)
    fig.suptitle(f'Flight {n} · every selected 2 s window, native readings\nNo smoothing, detrending, field-based acceptance or per-flight offsets',fontsize=14)
    save(fig,f'flight_{n}_selected_traces')

summary=dict(common_origin=dict(latitude=float(lat0),longitude=float(lon0)),selection_rules=RULES,
    counts={n:dict(high_native_points=len(high[n]),exploratory_windows=int((W.flight==n).sum()),
        original_strict_high_windows=int(((W.flight==n)&W.original_strict).sum()),
        selected_height_range_m=W.loc[W.flight==n,'height_m'].agg(['min','max']).tolist(),
        selected_field_mean_range_nt=W.loc[W.flight==n,'mean_nt'].agg(['min','max']).tolist()) for n in FLIGHTS},
    geometry_matches=int(P.passes_geometry.sum()),three_flight_matches=triples,nearest_pairs_not_necessarily_matches=nearest,
    method='Frozen Flight38 calibration; no per-flight recentering or field-based selection. Coordinates derived from logged GPS, height from projected downward lidar.',
    limitations=['No certification of true field or absolute accuracy. Strict and exploratory windows are distinguished.',
      'GPS uncertainty is metre-class and correlated; averaging does not prove centimetre-scale positions.',
      'Sensor boom/antenna lever arm not corrected. The plot locates the GPS receiver, not a surveyed magnetic sensing point.',
      'Local ground heights are assumed comparable; no common surveyed terrain/height datum.',
      'Two-second local bootstrap intervals and SD do not include calibration transfer, gain, ambient temporal changes or spatial gradients.',
      'Flight42 metadata says complete=false; usable samples are retained after sequence, timing, polarity and coverage checks.'],
    provenance=provenance)
(OUT/'summary.json').write_text(json.dumps(summary,indent=2))
assert all(W.n>=65) and not W.empty
assert all(W.groupby('flight').size().reindex(FLIGHTS,fill_value=0)>0)
assert len(P)==sum(len(W[W.flight==n])*len(W[W.flight==m]) for n,m in itertools.combinations(FLIGHTS,2))
assert not W.duplicated(['flight','start_s']).any()
assert np.allclose(W.east_m,coordinates(W.latitude,W.longitude)[0],atol=1e-6)
assert np.allclose(W.north_m,coordinates(W.latitude,W.longitude)[1],atol=1e-6)
assert len(W)==pd.DataFrame(checks).exploratory.sum()

rows=''.join(f'<tr><td>{r.flight}</td><td>{r.start_s:.0f}–{r.end_s:.0f}</td><td>{r.height_m:.2f}</td><td>{r.latitude:.7f}, {r.longitude:.7f}</td><td>{r.mean_nt:,.1f}</td><td>{r.sd_nt:.1f}</td><td>{"Strict" if r.original_strict else "Exploratory"}</td></tr>' for r in W.itertuples())
figures=['three_flights_3d','gps_and_height_comparison','cross_flight_geometry']+(['matched_readings'] if matched_ids else [])+[f'flight_{n}_selected_traces' for n in FLIGHTS]
imgs=''.join(f'<a href="{name}.svg"><img src="{name}.png" alt="{name.replace("_"," ")}"></a>' for name in figures)
limits=''.join(f'<li>{t}</li>' for t in summary['limitations'])
html=f'''<!doctype html><meta charset="utf-8"><title>Flights 41–43 GPS and field comparison</title>
<style>body{{font:16px system-ui;max-width:1500px;margin:30px auto;padding:0 20px;color:#182c39}}img{{width:100%;margin:20px 0}}td,th{{padding:8px;border-bottom:1px solid #ddd;text-align:left}}table{{border-collapse:collapse}}a{{color:#176e9d}}code{{white-space:pre-wrap}}</style>
<h1>Flights 41–43: GPS, height and corrected field</h1>
<p>All valid powered readings at least 2 m above local ground are shown as context. Larger symbols represent all {len(W)} windows passing explicitly relaxed motion criteria, chosen without looking at magnetic values. Only {int(W.original_strict.sum())} also pass the earlier strict test.</p>
<p><b>{int(P.passes_geometry.sum())} cross-flight geometry matches; {len(triples)} three-flight matches.</b> Geometry requires ≤1 m horizontal distance and ≤0.25 m height difference. Metre-class GPS cannot prove identical physical positions. No flight offsets were fitted to improve agreement.</p>
<p><a href="selected_windows.csv">Selected window data</a> · <a href="all_cross_flight_pairs.csv">Every cross-flight comparison</a> · <a href="all_window_selection_checks.csv">Every accepted/rejected window</a> · <a href="summary.json">Results and provenance</a> · <a href="selection_rules.json">Exact selection rules</a> · <a href="gps_comparison.zip">Download all results</a></p>
{imgs}<h2>Every selected window</h2><p>SD describes observed short-term scatter, not error in the true field. Native points are not independent.</p>
<table><tr><th>Flight</th><th>Time (s)</th><th>Height (m)</th><th>Latitude, longitude</th><th>Mean (nT)</th><th>SD (nT)</th><th>Qualification</th></tr>{rows}</table>
<h2>Limits</h2><ul>{limits}</ul><h2>Rules fixed before checking field agreement</h2><code>{json.dumps(RULES,indent=2)}</code>'''
(OUT/'index.html').write_text(html)
with zipfile.ZipFile(OUT/'gps_comparison.zip','w',zipfile.ZIP_DEFLATED) as z:
    for p in sorted(OUT.iterdir()):
        if p.is_file() and p.suffix!='.zip':z.write(p,p.name)
    z.write(Path(__file__),Path(__file__).name)
print(json.dumps(summary,indent=2))
print('PASS: common-coordinate projection, complete pair enumeration, selection coverage, no magnetic selection')
