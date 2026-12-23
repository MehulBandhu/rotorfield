"""Scalar magnetic averages and lidar on shared recording-time axes; fixed calibration."""
from pathlib import Path
import json
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.ticker import AutoMinorLocator,MaxNLocator

ROOT=Path(__file__).resolve().parent;O=ROOT/'height_averages';O.mkdir(exist_ok=True)
plt.rcParams.update({'font.family':'sans-serif','font.sans-serif':['Helvetica','Arial','DejaVu Sans'],
 'font.size':9,'axes.labelsize':10,'axes.titlesize':10,'axes.linewidth':.8,
 'xtick.direction':'in','ytick.direction':'in','xtick.top':True,'ytick.right':True,'svg.fonttype':'none'})
summary=[]
def aggregate(d,seconds):
 rows=[]
 for group,s in d.groupby(np.floor(d.t/seconds).astype(int)):
  lo=group*seconds;hi=lo+seconds
  complete=(len(s)>=25*seconds and s.t.max()-s.t.min()>=seconds-.1 and s.t.diff().max()<.1)
  h=s.height_m.dropna();validheight=len(h)>=.8*len(s)
  rows.append(dict(start_s=lo,end_s=hi,t=lo+seconds/2,n=len(s),complete=complete,
   mean_nt=float(s.native_corrected_total_nt.mean()) if complete else np.nan,
   sd_nt=float(s.native_corrected_total_nt.std(ddof=1)) if complete else np.nan,
   height_m=float(h.median()) if validheight else np.nan,
   height_p10_m=float(h.quantile(.1)) if validheight else np.nan,
   height_p90_m=float(h.quantile(.9)) if validheight else np.nan,
   height_valid_fraction=len(h)/len(s)))
 return pd.DataFrame(rows)

for n in [45,47]:
 d=pd.read_csv(ROOT/f'results/flight_{n}_native.csv')
 field=pd.read_csv(ROOT/f'stable_all/flight_{n}_native_corrected_airborne.csv')
 d=pd.merge_asof(field,d[['t','height_m']],on='t',direction='nearest',tolerance=1e-7)
 assert len(d)==len(field) and d.native_corrected_total_nt.notna().all()
 one=aggregate(d,1);five=aggregate(d,5)
 # Disjoint scalar bins preserve their weighted aggregate without treating correlated samples as independent.
 weighted=(one.loc[one.complete,'mean_nt']*one.loc[one.complete,'n']).sum()/one.loc[one.complete,'n'].sum()
 keep=d[np.floor(d.t).isin(one.loc[one.complete,'start_s'])]
 np.testing.assert_allclose(weighted,keep.native_corrected_total_nt.mean(),atol=1e-8)
 one.to_csv(O/f'flight_{n}_1s.csv',index=False);five.to_csv(O/f'flight_{n}_5s.csv',index=False)
 lo,hi=json.loads((ROOT/f'results/flight_{n}_summary.json').read_text())['airborne_span_s']
 fig,(ax,ah)=plt.subplots(2,1,sharex=True,figsize=(8,5),gridspec_kw={'height_ratios':[2,1],'hspace':.08})
 ax.errorbar(one.t,one.mean_nt,yerr=one.sd_nt,fmt='o-',ms=2.5,lw=.7,elinewidth=.5,
   color='#0072B2',ecolor='#aecfdf',capsize=0,label='1 s mean ± within-bin SD',zorder=2)
 ax.plot(five.t,five.mean_nt,'o-',c='#222222',ms=3,lw=1.35,label='5 s mean',zorder=3)
 ax.set_title(f'Flight {n}: averaged magnetic field aligned with height',loc='left',pad=10)
 ax.set_ylabel('Corrected total field (nT)');ax.ticklabel_format(axis='y',style='plain',useOffset=False)
 ax.yaxis.set_major_locator(MaxNLocator(6,integer=True));ax.legend(frameon=False,fontsize=8,loc='best')
 ah.plot(d.t,d.height_m,color='#c5c5c5',lw=.5)
 ah.fill_between(one.t,one.height_p10_m,one.height_p90_m,color='#D55E00',alpha=.15,lw=0)
 ah.plot(one.t,one.height_m,c='#D55E00',lw=1,label='1 s median lidar height')
 ah.set_ylabel('Height (m)');ah.set_xlabel('Time from recording start (s)');ah.set_xlim(lo,hi);ah.set_ylim(bottom=0)
 ah.yaxis.set_major_locator(MaxNLocator(4));ah.legend(frameon=False,fontsize=8,loc='best')
 for a in [ax,ah]:a.xaxis.set_minor_locator(AutoMinorLocator());a.yaxis.set_minor_locator(AutoMinorLocator())
 fig.subplots_adjust(left=.115,right=.985,top=.92,bottom=.12)
 for ext in ['png','svg']:fig.savefig(O/f'flight_{n}_field_height.{ext}',dpi=210)
 plt.close(fig)
 # Highest previously selected lower-motion window, retaining all native scalar samples.
 windows=pd.read_csv(ROOT/'results/high_lower_motion_windows.csv')
 r=windows[(windows.flight==n)&(windows.method=='ellipsoid47')].sort_values('height_m',ascending=False).iloc[0]
 s=d[d.t.between(r.start_s,r.end_s,inclusive='left')]
 summary.append(dict(flight=n,start_s=r.start_s,end_s=r.end_s,height_m=float(s.height_m.median()),
   mean_nt=float(s.native_corrected_total_nt.mean()),sd_nt=float(s.native_corrected_total_nt.std(ddof=1)),n=len(s)))
 print(f'Flight {n}: {int(one.complete.sum())} complete 1 s bins, {int(five.complete.sum())} complete 5 s bins; native scalar averages, height gaps preserved.')

pd.DataFrame(summary).to_csv(O/'highest_lower_motion_native_summary.csv',index=False)
(O/'README.txt').write_text('Frozen Flight38 ellipsoid + Flight47 static residual TL applied per native SET/RESET pair.\n'
 'Averages are non-overlapping scalar field bins, not vector averages. 1 s means use all original paired samples; 5 s means are an alternative time resolution.\n'
 'Magnetic bars: plus/minus one within-bin sample SD, not standard error, confidence interval or absolute accuracy. Samples may be correlated.\n'
 'Incomplete bins (less than 25 samples/s, more than 0.1 s missing time or insufficient time span) are omitted.\n'
 'Height: native projected lidar with 1 s median and P10–P90 band; minimum 80% finite coverage, gaps retained. Projection assumes level ground; no surveyed sensor height/lever arm.\n'
 'No height-based field correction, field mean alignment, per-flight refit or environmental correction. Flight47 is a source flight.\n')
print(pd.DataFrame(summary).round(2).to_string(index=False))
