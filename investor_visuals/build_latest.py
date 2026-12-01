"""Individual physics-journal-style figures, using unchanged flight measurements."""
from pathlib import Path
import hashlib,json,zipfile
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.ticker import AutoMinorLocator,FuncFormatter,MultipleLocator

ROOT=Path(__file__).resolve().parent
OUT=ROOT/'2026_12_01';OUT.mkdir(exist_ok=True)
SOURCE=ROOT.parent/'interference_study/flights_0041_0043/results'
BLUE='#0072b2';ORANGE='#d55e00';GREY='#a5a5a5'
plt.rcParams.update({'font.family':'Helvetica','font.size':9,'axes.labelsize':10,
    'xtick.labelsize':8.5,'ytick.labelsize':8.5,'legend.fontsize':8.5,
    'mathtext.fontset':'stixsans','text.color':'black','axes.labelcolor':'black',
    'xtick.color':'black','ytick.color':'black','axes.edgecolor':'black',
    'axes.linewidth':.7,'axes.spines.top':True,'axes.spines.right':True,
    'axes.spines.left':True,'axes.spines.bottom':True,'xtick.top':True,'ytick.right':True,
    'xtick.direction':'in','ytick.direction':'in','xtick.major.size':4,'ytick.major.size':4,
    'xtick.minor.size':2,'ytick.minor.size':2,'xtick.major.width':.7,'ytick.major.width':.7,
    'axes.grid':False,'legend.frameon':False,'legend.handlelength':2.5,
    'legend.borderaxespad':.7,'legend.labelspacing':.5,'svg.fonttype':'none',
    'ps.fonttype':42,'pdf.fonttype':42,'savefig.facecolor':'white','figure.facecolor':'white'})
d=pd.read_csv(SOURCE/'flight_43_native.csv');air=d.height_qualified_airborne
raw_sd=d.loc[air,'raw_total_nt'].std();corrected_sd=d.loc[air,'corrected_total_nt'].std()
# The longest high interval is selected without examining magnetic variation.
mask=(air&(d.height_m>=4)).to_numpy()
starts=np.flatnonzero(np.diff(np.r_[False,mask,False].astype(int))==1)
ends=np.flatnonzero(np.diff(np.r_[False,mask,False].astype(int))==-1)
i,j=max(zip(starts,ends),key=lambda q:d.t.iloc[q[1]-1]-d.t.iloc[q[0]])
detail=d.iloc[i:j].copy();detail['bin_start_s']=np.floor(detail.t*2)/2
bins=detail.groupby('bin_start_s').agg(n=('corrected_total_nt','size'),t_first=('t','min'),t_last=('t','max'),
    t=('t','mean'),mean_nt=('corrected_total_nt','mean'),sd_nt=('corrected_total_nt','std'))
bins=bins[(bins.n>=15)&((bins.t_last-bins.t_first)>=.35)].reset_index()
native_sd=detail.corrected_total_nt.std();averaged_sd=bins.mean_nt.std()
w=pd.read_csv(SOURCE/'gps_comparison/selected_windows.csv')
matched=pd.read_csv(SOURCE/'gps_comparison/geometry_matched_pairs.csv')
ids=set(matched['first'])|set(matched['second']);near=w[w.window_id.isin(ids)].copy()

files=[];captions={}
def canvas(left=.16):
    fig,ax=plt.subplots(figsize=(150/25.4,90/25.4))
    fig.subplots_adjust(left=left,right=.965,bottom=.19,top=.965)
    ax.xaxis.set_minor_locator(AutoMinorLocator(2));ax.yaxis.set_minor_locator(AutoMinorLocator(2))
    ax.tick_params(which='minor',top=True,right=True)
    return fig,ax

def field(axis):axis.set_major_formatter(FuncFormatter(lambda x,pos:f'{x:.0f}'))
def save(fig,name,caption):
    fig.canvas.draw();renderer=fig.canvas.get_renderer();frame=fig.bbox
    for ax in fig.axes:
        box=ax.get_tightbbox(renderer)
        assert box.x0>=-1 and box.y0>=-1 and box.x1<=frame.x1+1 and box.y1<=frame.y1+1,(name,box,frame)
    for ext in ['png','svg','eps']:
        p=OUT/f'{name}.{ext}';fig.savefig(p,dpi=300);files.append(p)
    captions[name]=caption;plt.close(fig)

fig,ax=canvas()
ax.plot(d.t,np.where(air,d.raw_total_nt,np.nan),color=BLUE,lw=.65,
    label=f'Uncalibrated ($s={raw_sd:.0f}$ nT)')
ax.plot(d.t,np.where(air,d.corrected_total_nt,np.nan),color=ORANGE,lw=.9,ls='--',
    label=f'Calibrated ($s={corrected_sd:.0f}$ nT)')
ax.set(xlim=(50,205),ylim=(40000,54000),xlabel='Recording time (s)',ylabel='Total field (nT)')
ax.xaxis.set_major_locator(MultipleLocator(25));ax.yaxis.set_major_locator(MultipleLocator(2000))
field(ax.yaxis);ax.legend(loc='upper left')
save(fig,'01_calibration_transfer',
    'Flight 43 before and after fixed Flight 38 calibration; 6320 airborne pairs. Legend s denotes sample standard deviation; no test-flight refitting.')

fig,ax=canvas()
ax.plot(detail.t,detail.corrected_total_nt,color=GREY,lw=.55,label=rf'Native ($n={len(detail)},\ s={native_sd:.0f}$ nT)')
ax.plot(bins.t,bins.mean_nt,color=ORANGE,lw=1.05,marker='o',ms=2.2,
    label=rf'0.5 s means ($n={len(bins)},\ s={averaged_sd:.0f}$ nT)')
ax.set(xlim=(detail.t.iloc[0],detail.t.iloc[-1]),ylim=(41190,41480),xlabel='Recording time (s)',ylabel='Corrected field (nT)')
ax.xaxis.set_major_locator(MultipleLocator(2));ax.yaxis.set_major_locator(MultipleLocator(50))
field(ax.yaxis);ax.legend(loc='upper right')
save(fig,'02_higher_flight_signal',
    'Flight 43, longest continuous segment above 4 m (60–82 s). Native readings and non-overlapping 0.5 s means; no detrending. This is not a strict quiet-flight interval.')

# Normalize both distributions independently; the means are correlated time-series summaries.
fig,ax=canvas()
edges=np.arange(np.floor(detail.corrected_total_nt.min()/10)*10,
    np.ceil(detail.corrected_total_nt.max()/10)*10+10,10)
h1,_,_=ax.hist(detail.corrected_total_nt,bins=edges,density=True,histtype='step',color=BLUE,lw=1,
    label=f'Native: n = {len(detail)}, s = {native_sd:.0f} nT')
h2,_,_=ax.hist(bins.mean_nt,bins=edges,density=True,histtype='step',color=ORANGE,lw=1.1,ls='--',
    label=f'0.5 s means: n = {len(bins)}, s = {averaged_sd:.0f} nT')
ax.set(xlabel='Corrected field (nT)',ylabel='Probability density (nT$^{-1}$)',ylim=(0,max(h1.max(),h2.max())*1.3))
ax.xaxis.set_major_locator(MultipleLocator(50));field(ax.xaxis)
ax.legend(loc='upper right')
save(fig,'03_field_distributions',
    'Distributions of the same Flight 43 interval; 10 nT bins and unit-area normalization. Samples are temporally correlated; these are not isolated instrument-noise distributions.')

fig,ax=canvas(left=.30)
for k,r in enumerate(near.itertuples()):
    ax.errorbar(r.mean_nt,k,xerr=r.sd_nt,fmt='o' if r.flight==41 else 's',ms=4,
        color=BLUE if r.flight==41 else ORANGE,elinewidth=1,capsize=3,capthick=.8)
ax.set_yticks(range(len(near)),[f'Flight {r.flight}: {r.start_s:.0f}–{r.end_s:.0f} s' for r in near.itertuples()])
ax.yaxis.set_minor_locator(plt.NullLocator())
ax.set(xlim=(41110,41290),xticks=[41125,41175,41225,41275],ylim=(len(near)-.5,-.5),xlabel='Corrected field (nT)')
field(ax.xaxis)
save(fig,'04_nearby_readings',
    'Nearby Flight 41–42 windows: mean ±1 standard deviation. Reported horizontal separation 0.61–0.74 m; GPS coincidence is unverified. All windows meet relaxed motion criteria only.')

detail.to_csv(OUT/'high_flight_native.csv',index=False);bins.to_csv(OUT/'half_second_means.csv',index=False)
near.to_csv(OUT/'nearby_windows.csv',index=False)
references=[
    dict(title='IOP: Writing your journal article — figures',url='https://publishingsupport.iopscience.iop.org/publishing-support/authors/authoring-for-journals/writing-journal-article/#figures'),
    dict(title='APS / Physical Review: Author style guide, figure guidelines',url='https://res.cloudinary.com/apsphysics/image/upload/v1736779890/APS_Journals_Style_Guide_Authors_Nov2024_ua91lv.pdf#page=43')]
stats=dict(flight43_airborne=dict(n=int(air.sum()),raw_sd_nt=float(raw_sd),corrected_sd_nt=float(corrected_sd),
    scatter_reduction_percent=float(100*(1-corrected_sd/raw_sd))),
    higher_flight=dict(selection='Longest continuous valid powered interval at projected height ≥4m',
        start_s=float(detail.t.iloc[0]),end_s=float(detail.t.iloc[-1]),n=len(detail),mean_nt=float(detail.corrected_total_nt.mean()),
        native_sd_nt=float(native_sd),half_second_bins=len(bins),averaged_series_sd_nt=float(averaged_sd),
        averaging='Fixed non-overlapping 0.5s recording-clock bins; ≥15 native pairs and ≥0.35s sample span. No detrending.'),
    nearby_comparison=dict(window_ids=near.window_id.tolist(),differences_nt=matched.delta_b_minus_a_nt.tolist(),
        independent_repeat_tests=False,strict_cross_flight_repeats=0),
    calibration='Frozen Flight38 static ellipsoid; no test-flight fitting. Absolute gain and field truth are unverified.',
    layout=dict(individual_width_mm=150,individual_height_mm=90,font='Helvetica',font_sizes_pt=[8.5,9,10],
        palette=dict(blue=BLUE,vermillion=ORANGE,grey=GREY),standalone_figures=4,composite=False,
        note='Implementation of IOP/APS conventions; neither publisher mandates one universal colour palette.'),
    style_references=references,captions=captions,
    source_sha256={str(p):hashlib.sha256(p.read_bytes()).hexdigest() for p in [SOURCE/'flight_43_native.csv',SOURCE/'gps_comparison/selected_windows.csv',SOURCE/'gps_comparison/geometry_matched_pairs.csv']})
(OUT/'stats_and_methods.json').write_text(json.dumps(stats,indent=2))
(OUT/'captions.txt').write_text('\n\n'.join(f'Figure {k}. {c}' for k,c in enumerate(captions.values(),1))+'\n')
cards=''.join(f'<figure><a href="{name}.svg"><img src="{name}.png" alt="{caption}"></a><figcaption><b>Figure {k}.</b> {caption}</figcaption><p class="downloads"><a href="{name}.png">PNG</a> · <a href="{name}.svg">SVG</a> · <a href="{name}.eps">EPS</a></p></figure>' for k,(name,caption) in enumerate(captions.items(),1))
refs='; '.join(f'<a href="{r["url"]}">{r["title"]}</a>' for r in references)
(OUT/'index.html').write_text(f'''<!doctype html><html lang="en"><meta charset="utf-8"><meta name="viewport" content="width=device-width, initial-scale=1"><title>Measured magnetic flight results</title>
<style>body{{font:15px Helvetica,Arial,sans-serif;color:#000;background:#fff;max-width:800px;padding:20px;margin:10px auto}}figure{{margin:24px 0 45px}}img{{display:block;width:100%;height:auto}}figcaption{{font-size:13px;line-height:1.5;margin:10px 0}}a{{color:#0072b2}}.downloads,details{{font-size:12px;line-height:1.5}}</style>
<body>{cards}<p><a href="investor_visuals.zip">Download all four figures</a> · <a href="stats_and_methods.json">Statistics and methods</a></p>
<details><summary>Methods and style references</summary><p>{refs}</p>
<p>All s values denote sample standard deviation, not absolute accuracy. No Gaussian noise model is fitted. Panel filtering does not remove slow field changes. The nearby comparisons reuse one Flight41 reference window; no per-flight field offsets were fitted. Airborne selection: armed, discharge &gt;12 A, valid projected height ≥0.5 m. The sensor-to-GPS lever arm, ground datum and absolute field are not independently verified.</p></details></body></html>''')

# Explicit membership excludes the superseded combined figure and earlier designs.
with zipfile.ZipFile(OUT/'investor_visuals.zip','w',zipfile.ZIP_DEFLATED) as z:
    for p in files+[OUT/x for x in ['index.html','captions.txt','stats_and_methods.json','high_flight_native.csv','half_second_means.csv','nearby_windows.csv']]:
        z.write(p,p.name)
    z.write(Path(__file__),Path(__file__).name)
assert len(detail)==936 and len(near)==4 and len(matched)==3 and len(bins)==44
assert np.isclose(raw_sd,1710.3503137410796) and np.isclose(corrected_sd,249.48610680834807)
assert detail.height_m.min()>=4 and bins.n.min()>=15
assert np.isclose(np.sum(h1*np.diff(edges)),1) and np.isclose(np.sum(h2*np.diff(edges)),1)
for r in bins.itertuples():
    values=detail.loc[detail.bin_start_s==r.bin_start_s,'corrected_total_nt']
    assert len(values)==r.n and np.isclose(values.mean(),r.mean_nt)
print('PASS: four standalone graphs; labels within canvas; unchanged measurements and statistics; 44 bin means; unit-area histograms.')
