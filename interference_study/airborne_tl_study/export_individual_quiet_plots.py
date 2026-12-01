"""One image per method and window; frozen parameters and identical axes."""
from pathlib import Path
import ast,json,zipfile
import numpy as np
import pandas as pd
from scipy import signal
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.ticker import AutoMinorLocator,FuncFormatter,MultipleLocator
ROOT=Path(__file__).resolve().parent;P=ROOT/'quiet_comparison';OUT=P/'individual_plots';OUT.mkdir(exist_ok=True)
# Reuse only the exact feature definitions, without rerunning the sensitivity study.
tree=ast.parse((ROOT/'compare_quiet_fields.py').read_text())
exec(compile(ast.Module(body=[x for x in tree.body if isinstance(x,ast.FunctionDef) and x.name in ['matrix','features']],type_ignores=[]),'frozen_features','exec'))
FS=20.;O=ROOT/'results';C=ROOT.parent/'calibration_0038/results/revised_calibration'
w=np.array(json.loads((C/'model.json').read_text())['parameters'])
m=json.loads((O/'models.json').read_text());pool=json.loads((O/'pooled_models.json').read_text())
anchor=float(pd.read_csv(P/'raw_tl37_dc_gauge.csv').source_anchor_nt.iloc[0])
windows=pd.read_csv(P/'windows.csv');expected=pd.read_csv(P/'all_window_methods.csv')
keys=['F43_72','F37_96','F41_172','F42_124','F42_92']
methods=[('ellipsoid38','Flight 38 ellipsoid','#555555'),('rawtl37_anchored','Flight 37 full TL (source-anchored)','#0072b2'),
    ('residual42','Flight 38 ellipsoid + Flight 42 TL','#8652a1'),('pooled4142','Flight 38 ellipsoid + Flights 41/42 TL + current','#d55e00')]
D={}
for n in [37,41,42,43]:
 src=O/'flight_37_native.csv' if n==37 else ROOT.parent/f'flights_0041_0043/results/flight_{n}_native.csv'
 d=pd.read_csv(src);z=d[d[['bx_ut','by_ut','bz_ut','discharge_a']].notna().all(axis=1)]
 fine=np.arange(np.ceil(z.t.iloc[0]*40),np.floor(z.t.iloc[-1]*40))/40
 a=np.column_stack([np.interp(fine,z.t,z[c]) for c in ['bx_ut','by_ut','bz_ut','discharge_a']])
 a=signal.sosfiltfilt(signal.butter(6,8,fs=40,output='sos'),a,axis=0)[::2];t=fine[::2];v=a[:,:3];I=a[:,3]
 cv=(v-w[:3])@matrix(w).T;f=features(cv,I);rawf=features(v,I);base=np.linalg.norm(cv,axis=1)*1000
 e=m['37_raw_TL_full'];p=np.linalg.norm(v,axis=1)*1000-(rawf[:,:16]-e['reference_feature_mean'])@np.array(e['coefficients'])-anchor
 q=m['42_residual_TL_static'];r=pool['41+42_residual_TL_full_current']
 D[n]=dict(t=t,ellipsoid38=base,rawtl37_anchored=p,
    residual42=base-(f[:,:8]-q['reference_feature_mean'])@np.array(q['coefficients']),
    pooled4142=base-(f-r['reference_feature_mean'])@np.array(r['coefficients']))
plt.rcParams.update({'font.family':'Helvetica','font.size':9,'axes.labelsize':10,'legend.fontsize':8,
    'axes.linewidth':.7,'xtick.direction':'in','ytick.direction':'in','xtick.top':True,'ytick.right':True,
    'legend.frameon':False,'svg.fonttype':'none'})
sections=[];exports=[];stats=[]
for key in keys:
 r=windows[windows.window_id==key].iloc[0];a=D[r.flight];ix=(a['t']>=r.start_s)&(a['t']<r.end_s)
 values=np.concatenate([a[k][ix] for k,_,_ in methods]);lo=np.floor((values.min()-10)/25)*25;hi=np.ceil((values.max()+10)/25)*25
 group=[];csv=pd.DataFrame({'t':a['t'][ix]})
 for name,label,color in methods:
  v=a[name][ix];csv[name]=v
  reference=expected[(expected.window_id==key)&(expected.method==name)].iloc[0]
  assert len(v)==reference.n and abs(v.mean()-reference.mean_nt)<1e-8 and abs(v.std(ddof=1)-reference.sd_nt)<1e-8
  fig,ax=plt.subplots(figsize=(150/25.4,90/25.4));fig.subplots_adjust(left=.17,right=.97,bottom=.19,top=.96)
  ax.plot(a['t'][ix],v,'.-',ms=2.8,lw=.8,color=color,label=f'{label}\nMean {v.mean():.0f} nT; standard deviation {v.std(ddof=1):.0f} nT')
  ax.set(xlim=(r.start_s,r.end_s),ylim=(lo,hi),xlabel='Recording time (s)',ylabel='Corrected total field (nT)')
  ax.xaxis.set_major_locator(MultipleLocator(.5));ax.xaxis.set_minor_locator(AutoMinorLocator(2))
  ax.yaxis.set_major_locator(MultipleLocator(50 if hi-lo<=350 else 100));ax.yaxis.set_minor_locator(AutoMinorLocator(2))
  ax.yaxis.set_major_formatter(FuncFormatter(lambda x,pos:f'{x:.0f}'));ax.legend(loc='best')
  stem=f'{key}_{name}'
  for ext in ['png','svg']:
   path=OUT/f'{stem}.{ext}';fig.savefig(path,dpi=300);exports.append(path)
  plt.close(fig)
  stats.append(dict(window_id=key,method=name,mean_nt=float(v.mean()),sd_nt=float(v.std(ddof=1)),ymin_nt=lo,ymax_nt=hi))
  group.append(f'<figure><a href="{stem}.svg"><img loading="lazy" src="{stem}.png" alt="{label}"></a><figcaption>{label} · <a href="{stem}.png">PNG</a> · <a href="{stem}.svg">SVG</a></figcaption></figure>')
 csv.to_csv(OUT/f'{key}_series.csv',index=False);exports.append(OUT/f'{key}_series.csv')
 title=f'Flight {r.flight} · {r.start_s:.0f}–{r.end_s:.0f} s · {r.height_m:.2f} m · '+('strict motion criteria' if r.strict else 'relaxed motion criteria')
 if key=='F43_72':sections.append(f'<section><p>{title}</p>'+''.join(group)+'</section>')
 else:sections.append(f'<details><summary>{title}</summary>'+''.join(group)+'</details>')
pd.DataFrame(stats).to_csv(OUT/'plot_statistics.csv',index=False)
(OUT/'index.html').write_text('''<!doctype html><meta charset="utf-8"><meta name="viewport" content="width=device-width,initial-scale=1"><title>Individual high-window plots</title>
<style>body{font:14px/1.5 Helvetica,Arial;max-width:900px;margin:25px auto;padding:20px}img{width:100%;height:auto}figure{margin:24px 0 36px}a{color:#0072b2}details{margin:20px 0}summary{cursor:pointer}</style>
<p>One image per plot. Same absolute axes within each region. All methods:20 Hz evaluation after an8 Hz low-pass. TL37's field reference comes from its source training data only. These plots show reading scatter,not absolute accuracy.</p>'''+''.join(sections)+'<p><a href="individual_plots.zip">Download all20PNG/SVGplots anddata</a></p>')
with zipfile.ZipFile(OUT/'individual_plots.zip','w',zipfile.ZIP_DEFLATED) as z:
 for path in exports+[OUT/'plot_statistics.csv',OUT/'index.html',Path(__file__)]:z.write(path,path.name)
assert len(stats)==20
print(OUT/'index.html');print('PASS:20standaloneplots,identicalaxes per region,all statistics match frozen comparison.')
