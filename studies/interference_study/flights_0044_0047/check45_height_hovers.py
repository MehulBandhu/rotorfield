"""Flight45 height comparison: apply existing gates at low heights without retuning."""
from pathlib import Path
import json
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.ticker import AutoMinorLocator

ROOT=Path(__file__).resolve().parent;O=ROOT/'flight45_height_hovers';O.mkdir(exist_ok=True)
d=pd.read_csv(ROOT/'results/flight_45_native.csv')
f=pd.read_csv(ROOT/'stable_all/flight_45_native_corrected_airborne.csv')
d=pd.merge_asof(f,d[['t','height_m','armed','discharge_a','gyro_norm_deg_s','roll_deg','pitch_deg','yaw_deg','latitude','longitude','gps_speed_m_s']],on='t',direction='nearest',tolerance=1e-7)
q=pd.read_csv(ROOT/'results/flight_45_quiet_selection.csv')
limits={'gyro_rms_deg_s':20,'roll_sd_deg':2.5,'pitch_sd_deg':2.5,'yaw_sd_deg':3,'current_sd_a':.8,'height_p90_p10_m':.2,'gps_speed_m_s':.35}
rows=[]
for r in q.itertuples():
 s=d[d.t.between(r.start_s,r.end_s,inclusive='left')]
 if len(s)<65 or s[['height_m','armed','discharge_a','gyro_norm_deg_s','roll_deg','pitch_deg','yaw_deg','latitude','longitude','gps_speed_m_s']].isna().any().any():continue
 if not ((s.armed==1).all() and (s.discharge_a>12).all() and r.height_m>=.5 and r.range_valid_fraction>=.9):continue
 failed=[key for key,limit in limits.items() if getattr(r,key)>limit]
 val=s.native_corrected_total_nt.to_numpy()
 rows.append(dict(start_s=r.start_s,end_s=r.end_s,height_m=r.height_m,mean_nt=float(val.mean()),sd_nt=float(val.std(ddof=1)),
  passes_relaxed=len(failed)==0,passes_original_strict=bool(r.accepted),failed='; '.join(failed),
  threshold_ratio=max(getattr(r,k)/v for k,v in limits.items()),
  latitude=float(s.latitude.median()),longitude=float(s.longitude.median()),
  **{k:getattr(r,k) for k in limits}))
w=pd.DataFrame(rows);w.to_csv(O/'all_2s_windows.csv',index=False)
assert not w[(w.height_m<10)&w.passes_relaxed].shape[0]
a=pd.read_csv(ROOT/'height_averages/flight_45_1s.csv')
a=a[a.complete & a.height_m.ge(.5)].copy();turn=float(a.loc[a.height_m.idxmax(),'t'])
a['branch']=np.where(a.t<=turn,'Climb / earlier flight','Descent / later flight')
a['height_band']=pd.cut(a.height_m,[.5,3,6,9,12,14,17],right=False)
bands=a.groupby(['height_band','branch'],observed=True).agg(one_second_bins=('mean_nt','size'),median_height_m=('height_m','median'),
 mean_nt=('mean_nt','mean'),between_bin_sd_nt=('mean_nt','std')).reset_index()
bands.to_csv(O/'height_bands.csv',index=False)
a.to_csv(O/'one_second_means.csv',index=False)
plt.rcParams.update({'font.family':'sans-serif','font.sans-serif':['Helvetica','Arial','DejaVu Sans'],'font.size':9,
 'axes.labelsize':10,'axes.titlesize':10,'xtick.direction':'in','ytick.direction':'in','xtick.top':True,'ytick.right':True,'svg.fonttype':'none'})
fig,ax=plt.subplots(figsize=(7.3,4.2))
for name,color,marker in [('Climb / earlier flight','#0072B2','o'),('Descent / later flight','#D55E00','^')]:
 z=a[a.branch==name];ax.scatter(z.height_m,z.mean_nt,c=color,marker=marker,s=13,alpha=.45,label=f'{name}: 1 s means')
 b=bands[bands.branch==name].sort_values('median_height_m')
 ax.plot(b.median_height_m,b.mean_nt,marker+'-',color=color,lw=1.2,ms=4)
g=w[w.passes_relaxed];ax.scatter(g.height_m,g.mean_nt,marker='s',facecolors='none',edgecolors='#222222',s=75,lw=1.1,label='Passes relaxed 2 s hover screen',zorder=4)
near=w[(w.height_m<10)&(w.threshold_ratio<=1.1)]
ax.scatter(near.height_m,near.mean_nt,marker='D',facecolors='none',edgecolors='#666666',s=65,lw=1.1,label='Near 8 m: borderline; screen failed',zorder=4)
ax.set_title('Flight 45: corrected field versus height',loc='left',pad=10)
ax.set_xlabel('Projected lidar height (m)');ax.set_ylabel('Corrected total field (nT)');ax.set_xlim(0,17)
ax.ticklabel_format(axis='y',style='plain',useOffset=False);ax.xaxis.set_minor_locator(AutoMinorLocator());ax.yaxis.set_minor_locator(AutoMinorLocator())
ax.legend(frameon=False,fontsize=7.5,loc='lower right');fig.tight_layout(pad=1)
for ext in ['png','svg']:fig.savefig(O/f'field_vs_height.{ext}',dpi=210)
plt.close(fig)
report={'calibration':'Frozen Flight38 ellipsoid + Flight47 static residual TL; native scalar values, no new fit.',
 'screen':{'window_s':2,'minimum_native_pairs':65,'minimum_height_m':.5,'range_valid_min':.9,'armed':True,'discharge_min_a':12,**limits},
 'result':'No complete qualifying low (<10m) 2s window. 40–42s and104–106s are near-threshold candidates; both fail and are labelled separately.',
 'passing_windows':g.to_dict('records'),'near_threshold_below10m':near.to_dict('records'),
 'branch_split_time_s':turn,'plot_lines':'Means of complete 1s field means in predefined height bands; descriptive connecting lines, not a fitted height correction.',
 'caveats':['Existing strict screen excludes horizontal speed and thus does not alone prove hovering.',
 'Climb/descent labels refer to before/after peak height; includes earlier/later plateaus.',
 'Lower-height values largely come from transit. Field-height association is confounded by horizontal position, time, current, attitude and calibration.',
 'No pure vertical geological gradient or absolute field accuracy established.']}
(O/'assessment.json').write_text(json.dumps(report,indent=2))
print('Passing relaxed windows:');print(g[['start_s','end_s','height_m','mean_nt','sd_nt']].round(2).to_string(index=False))
print('Borderline below10m:');print(near[['start_s','end_s','height_m','mean_nt','sd_nt','failed']].round(2).to_string(index=False))
print(bands.round(2).to_string(index=False))
