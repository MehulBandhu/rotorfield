"""Full airborne field time series with the same frozen static residual correction."""
from pathlib import Path
import json
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.ticker import AutoMinorLocator,MaxNLocator

ROOT=Path(__file__).resolve().parent;O=ROOT/'stable_all'
p=json.loads((ROOT/'results/calibration_package.json').read_text());c=p['baseline_38'];e=p['selected_residual_47']
plt.rcParams.update({'font.family':'sans-serif','font.sans-serif':['Helvetica','Arial','DejaVu Sans'],'font.size':9,
 'axes.labelsize':10,'axes.titlesize':10,'xtick.direction':'in','ytick.direction':'in',
 'xtick.top':True,'ytick.right':True,'svg.fonttype':'none'})
for n in [45,47]:
 d=pd.read_csv(ROOT/f'results/flight_{n}_native.csv');s=pd.read_csv(O/f'flight_{n}_corrected_series.csv')
 lo,hi=json.loads((ROOT/f'results/flight_{n}_summary.json').read_text())['airborne_span_s']
 v=(d[['bx_ut','by_ut','bz_ut']].to_numpy()-np.array(c['offset_ut']))@np.array(c['matrix']).T
 u=v/np.linalg.norm(v,axis=1)[:,None];x,y,z=u.T
 X=np.column_stack([u,40*(x*x-z*z),40*(y*y-z*z),80*x*y,80*x*z,80*y*z])
 val=1000*np.linalg.norm(v,axis=1)-(X-e['reference_feature_mean'])@np.array(e['coefficients'])
 m=d.t.between(lo,hi,inclusive='left');k=s.t.between(lo,hi,inclusive='left')
 assert np.isfinite(val[m]).all() and k.sum()>1000
 pd.DataFrame({'t':d.t[m],'native_corrected_total_nt':val[m]}).to_csv(O/f'flight_{n}_native_corrected_airborne.csv',index=False)
 # Preserve native samples: averaging vectors during rapid rotation can depress their norm.
 fig,ax=plt.subplots(figsize=(8,3.5));ax.plot(d.t[m],val[m],c='#0072B2',lw=.5)
 ax.set_title(f'Flight {n}: corrected magnetic field during flight',loc='left',pad=9)
 ax.set_xlabel('Time from recording start (s)');ax.set_ylabel('Total field (nT)');ax.set_xlim(lo,hi)
 ax.ticklabel_format(axis='y',style='plain',useOffset=False);ax.yaxis.set_major_locator(MaxNLocator(7,integer=True))
 ax.xaxis.set_minor_locator(AutoMinorLocator());ax.yaxis.set_minor_locator(AutoMinorLocator())
 fig.tight_layout(pad=1)
 for ext in ['png','svg']:fig.savefig(O/f'flight_{n}_full_timeseries.{ext}',dpi=210)
 plt.close(fig)
 print(f'Flight {n}: {lo:g}–{hi:g} s; {int(m.sum())} native pairs, {int(k.sum())} filtered points; no field alignment or refit.')
