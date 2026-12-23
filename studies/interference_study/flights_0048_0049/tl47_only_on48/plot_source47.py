"""Source-flight plots: new47-only and existing correction, with fitting overlap explicit."""
from pathlib import Path
import hashlib,json
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.ticker import AutoMinorLocator
from fit47 import feature_native,transform,runmask

ROOT=Path(__file__).resolve().parent;P=ROOT.parents[1]/'flights_0044_0047';DEST=ROOT/'source47_plots';DEST.mkdir(exist_ok=True)
modelpath=ROOT/'results/frozen_47_only_models.json';modelhash=hashlib.sha256(modelpath.read_bytes()).hexdigest()
m=json.loads(modelpath.read_text());source=Path(m['source_path']);assert hashlib.sha256(source.read_bytes()).hexdigest()==m['source_sha256']
d=pd.read_csv(source);t=d.t.to_numpy();v=d[['bx_ut','by_ut','bz_ut']].to_numpy()
base,X=feature_native(t,transform(v,np.array(m['ellipsoid_parameters'])))
e=m['models'][m['source_only_selected_method']]
d['new47_only_nt']=base-(X[:,:e['terms']]-np.array(e['reference_feature_mean']))@np.array(e['coefficients'])
pack=json.loads((P/'results/calibration_package.json').read_text());c=pack['baseline_38'];old=pack['selected_residual_47']
vc=(v-np.array(c['offset_ut']))@np.array(c['matrix']).T;norm=np.linalg.norm(vc,axis=1);u=vc/norm[:,None];x,y,z=u.T
xx=np.c_[u,40*(x*x-z*z),40*(y*y-z*z),80*x*y,80*x*z,80*y*z]
d['existing38_TL47_nt']=norm*1000-(xx-np.array(old['reference_feature_mean']))@np.array(old['coefficients'])
d['used_for_fit']=runmask(t,m['fit_runs_s'])
np.testing.assert_allclose(d.loc[d.used_for_fit,'new47_only_nt'].mean(),m['source47_ellipsoid_training_mean_nt'],atol=1e-7)
span=d.in_flight_span&(d.armed==1)&(d.discharge_a>12);rows=[]
for k,s in d[span].groupby(np.floor(d.loc[span,'t']).astype(int)):
    if len(s)<25 or s.t.max()-s.t.min()<.9 or s.t.diff().max()>.1:continue
    h=s.height_m.dropna();valid=len(h)>=.8*len(s)
    rows.append(dict(start_s=int(k),t=k+.5,n=len(s),new47_only_nt=float(s.new47_only_nt.mean()),
        existing38_TL47_nt=float(s.existing38_TL47_nt.mean()),sample_sd_nt=float(s.new47_only_nt.std()),
        height_m=float(h.median()) if valid else np.nan,fit_fraction=float(s.used_for_fit.mean())))
a=pd.DataFrame(rows);keep=d[span&np.floor(d.t).isin(a.start_s)]
np.testing.assert_allclose(np.average(a.new47_only_nt,weights=a.n),keep.new47_only_nt.mean(),atol=1e-8)
a.to_csv(DEST/'flight47_field_height_1s.csv',index=False)
lo,hi=json.loads((P/'results/flight_47_summary.json').read_text())['airborne_span_s']
plt.rcParams.update({'font.family':'sans-serif','font.sans-serif':['Helvetica','Arial','DejaVu Sans'],'font.size':9,
    'axes.labelsize':10,'axes.titlesize':10,'axes.linewidth':.8,'xtick.direction':'in','ytick.direction':'in','xtick.top':True,'ytick.right':True,'svg.fonttype':'none'})
def style(ax):
    ax.xaxis.set_minor_locator(AutoMinorLocator());ax.yaxis.set_minor_locator(AutoMinorLocator());ax.ticklabel_format(axis='y',style='plain',useOffset=False)
def save(fig,name):
    for ext in ['png','svg']:fig.savefig(DEST/f'{name}.{ext}',dpi=220)
    plt.close(fig)

fig,(ax,ah)=plt.subplots(2,1,sharex=True,figsize=(8,5),gridspec_kw={'height_ratios':[2,1],'hspace':.08})
ax.plot(d.t,np.where(span,d.new47_only_nt,np.nan),c='#cccccc',lw=.35,label='Native 47-only corrected field')
gaps=a.start_s.diff().gt(1)
ax.plot(a.t,a.existing38_TL47_nt.mask(gaps),c='#0072B2',lw=.8,label='Previous: Flight 38 + TL47, 1 s means')
ax.plot(a.t,a.new47_only_nt.mask(gaps),c='#D55E00',lw=.9,label='New: Flight 47-only ellipsoid + TL, 1 s means')
ax.set_title('Flight 47: calibrated magnetic field aligned with height',loc='left',pad=10);ax.set_ylabel('Total field (nT)');ax.legend(frameon=False,fontsize=7.5,loc='best')
for i,(start,end) in enumerate(m['fit_runs_s']):
    for axis in [ax,ah]:axis.axvspan(start,end,color='#E69F00',alpha=.12,lw=0,label='Calibration fitting intervals' if axis==ah and i==0 else None)
ah.plot(d.t,d.height_m,c='#444444',lw=.75,label='Projected lidar clearance')
ah.set_ylabel('Clearance (m)');ah.set_xlabel('Time from recording start (s)');ah.set_ylim(bottom=0);ah.legend(frameon=False,fontsize=7.5)
for axis in [ax,ah]:axis.set_xlim(lo,hi);style(axis)
fig.subplots_adjust(left=.12,right=.98,bottom=.12,top=.92);save(fig,'flight47_field_aligned_height')

fig,ax=plt.subplots(figsize=(7.4,4.1));z=a[a.height_m.ge(.5)]
for fitting,c,marker,label in [(False,'#0072B2','o','Outside fitting intervals'),(True,'#D55E00','s','Fully inside fitting intervals')]:
    s=z[z.fit_fraction.eq(1) if fitting else z.fit_fraction.eq(0)]
    ax.scatter(s.height_m,s.new47_only_nt,c=c,marker=marker,s=19,alpha=.65,label=label,linewidths=0)
s=z[z.fit_fraction.between(0,1,inclusive='neither')]
if len(s):ax.scatter(s.height_m,s.new47_only_nt,c='#999999',marker='^',s=18,label='Partly inside fitting intervals',linewidths=0)
ax.set_title('Flight 47: calibrated field versus clearance',loc='left',pad=10);ax.set_xlabel('Projected clearance above surface (m)');ax.set_ylabel('Total field (nT)');ax.set_xlim(left=.4)
style(ax);ax.legend(frameon=False,fontsize=8);fig.tight_layout(pad=1);save(fig,'flight47_field_vs_height')

check=d[d.t.between(174,176,inclusive='left')]
summary={'calibration':'New47-only ellipsoid + static TL, with previous38+TL47 comparison; all models frozen, no new fitting.',
    'plot':'Native scalar-first correction, disjoint1s scalar means. Shaded periods and coloured height-plot points identify source47 fitting overlap.',
    'height':'Projected lidar clearance from surface, no street-level elevation or building offset.',
    'max_projected_clearance_m':float(d.height_m.max()),'high_window_s':[174,176],
    'high_window_height_m':float(check.height_m.median()),'high_window_new_mean_nt':float(check.new47_only_nt.mean()),
    'high_window_new_sd_nt':float(check.new47_only_nt.std()),'high_window_fit_overlap':bool(check.used_for_fit.any()),
    'caveat':'This is the source flight. Flatness inside fitting intervals is not independent validation. Sample scatter is not absolute accuracy.'}
(DEST/'METHOD.json').write_text(json.dumps(summary,indent=2))
assert hashlib.sha256(modelpath.read_bytes()).hexdigest()==modelhash
print(json.dumps(summary,indent=2));print('PASS: existing frozen models, scalar mean preservation, source hash unchanged.')
