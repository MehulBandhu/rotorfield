"""Export investor-facing scientific figures from the revised calibration outputs."""
from pathlib import Path
import json,zipfile,hashlib
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.ticker import MultipleLocator

ROOT=Path(__file__).resolve().parent
SOURCE=ROOT.parent/'interference_study/calibration_0038/results/revised_calibration'
INK='#173347';BLUE='#187d9a';TEAL='#137d70';GRAY='#9aa6b2';GOLD='#bb853b';BG='#fbfcfd'
plt.rcParams.update({'font.family':'DejaVu Sans','font.size':12,'axes.labelcolor':INK,'text.color':INK,'xtick.color':INK,'ytick.color':INK,'axes.edgecolor':'#c9d3db','axes.spines.top':False,'axes.spines.right':False,'axes.titleweight':'bold','savefig.facecolor':BG})


def canvas(title,subtitle,index):
    fig=plt.figure(figsize=(16,9),facecolor=BG)
    fig.text(.065,.925,title,fontsize=29,weight='bold',ha='left')
    fig.text(.065,.872,subtitle,fontsize=14,color='#556b7c',ha='left')
    fig.text(.935,.925,f'{index:02d}',ha='right',fontsize=13,color='#738696')
    return fig


def footer(fig,text):fig.text(.065,.045,text,fontsize=11,color='#556b7c',ha='left')
def save(fig,name):
    fig.savefig(ROOT/(name+'.png'),dpi=180)
    fig.savefig(ROOT/(name+'.svg'))
    plt.close(fig)


def main():
    metrics=pd.read_csv(SOURCE/'flight_metrics.csv');d=pd.read_csv(SOURCE/'flight_37_corrected_native.csv');q=pd.read_csv(SOURCE/'flight37_quiet_totals.csv');summary=json.loads((SOURCE/'summary.json').read_text())
    def metric(n,kind):return metrics[(metrics.flight==n)&(metrics.model==kind)].iloc[0]
    r37,c37=metric(37,'raw'),metric(37,'ellipsoid');gain=100*(1-c37.std_nt/r37.std_nt)
    high=summary['high_hover_flight37']
    fig=canvas(f'{gain:.0f}% lower observed field spread','A props-off calibration transferred to a separate flight without refitting.',1)
    ax=fig.add_axes([.08,.2,.85,.52]);m=(d.t>=20)&(d.t<330)&(d.ina_a>12)&(d.armed>.99)
    ax.plot(d.loc[m,'t'],d.loc[m,'btot_ut'],color=GRAY,lw=1.1,label='Measured')
    ax.plot(d.loc[m,'t'],d.loc[m,'corrected_total_nt']/1000,color=BLUE,lw=1.6,label='Corrected')
    ax.set(xlabel='Flight 37 recording time (s)',ylabel='Total magnetic magnitude (µT)',xlim=(20,330));ax.grid(axis='y',alpha=.17);ax.legend(loc='lower right',frameon=False,ncol=2)
    fig.text(.08,.765,f'{r37.std_nt/1000:.2f} µT',fontsize=25,weight='bold',color=GRAY);fig.text(.245,.765,f'{c37.std_nt:.0f} nT',fontsize=25,weight='bold',color=BLUE)
    fig.text(.08,.73,'Measured standard deviation',fontsize=11,color='#647889');fig.text(.245,.73,'Corrected standard deviation',fontsize=11,color='#647889')
    footer(fig,'Flight 38 calibration applied to Flight 37. Airborne interval: 20–330 s, armed, current >12 A. Spread is not absolute accuracy.')
    save(fig,'01_calibration_transfer')
    fig=canvas('Transfer tested on two flights','Calibration parameters came only from Flight 38. Neither test flight was used for fitting.',2)
    ax=fig.add_axes([.09,.22,.57,.56]);x=np.arange(2);before=np.array([metric(n,'raw').std_nt/1000 for n in [37,39]]);after=np.array([metric(n,'ellipsoid').std_nt/1000 for n in [37,39]])
    a=ax.bar(x-.18,before,width=.32,color=GRAY,label='Measured');b=ax.bar(x+.18,after,width=.32,color=BLUE,label='Corrected')
    ax.bar_label(a,labels=[f'{v:.2f}' for v in before],padding=6,fontsize=13);ax.bar_label(b,labels=[f'{v:.2f}' for v in after],padding=6,fontsize=13)
    ax.set(xticks=x,xticklabels=['Flight 37','Flight 39'],ylabel='Standard deviation (µT)',ylim=(0,6.1));ax.grid(axis='y',alpha=.17);ax.set_axisbelow(True);ax.legend(frameon=False,ncol=2,loc='upper right')
    fig.text(.72,.65,f'{100*(1-after[0]/before[0]):.0f}%',fontsize=43,weight='bold',color=BLUE);fig.text(.72,.59,'Lower spread in Flight 37',fontsize=12)
    fig.text(.72,.40,f'{100*(1-after[1]/before[1]):.0f}%',fontsize=43,weight='bold',color=BLUE);fig.text(.72,.34,'Lower spread in Flight 39',fontsize=12)
    footer(fig,'Native non-overlapping sensor pairs. Flight 37: 20–330 s. Flight 39: 5–33 s. Both armed, current >12 A. No extra smoothing.')
    save(fig,'02_two_flight_results')
    values=[];labels=[]
    for row in q.itertuples():
        s=d[d.t.between(row.start_s,row.end_s,inclusive='left')].corrected_total_nt.to_numpy();assert len(s)==row.n and np.isclose(s.mean(),row.mean_nt)
        values.append(s-s.mean());labels.append(f'{int(row.start_s)}–{int(row.end_s)} s')
    fig=canvas(f'Quiet-hover spread: {q.sd_nt.min():.0f}–{q.sd_nt.max():.0f} nT','Eight intervals selected using motion, current and height stability. Magnetic values were excluded from selection.',3)
    ax=fig.add_axes([.08,.23,.85,.54]);rng=np.random.default_rng(3738)
    ax.boxplot(values,positions=np.arange(1,9),widths=.44,whis=(5,95),showfliers=False,patch_artist=True,boxprops={'facecolor':'#d4e8ee','edgecolor':BLUE},medianprops={'color':TEAL,'linewidth':2},whiskerprops={'color':BLUE},capprops={'color':BLUE})
    for k,v in enumerate(values):ax.scatter(k+1+rng.uniform(-.12,.12,len(v)),v,s=11,color=BLUE,alpha=.32,edgecolors='none')
    ax.axhline(0,color='#617b8c',lw=.8);ax.set(xticks=np.arange(1,9),xticklabels=labels,ylabel='Field minus each interval mean (nT)',xlabel='Flight 37 recording time');ax.yaxis.set_major_locator(MultipleLocator(50));ax.grid(axis='y',alpha=.17)
    footer(fig,'Every retained sample is shown. Boxes: middle 50%. Whiskers: 5th–95th percentiles. Spread includes real changes and residual interference.')
    save(fig,'03_quiet_hover_distributions')
    fig=canvas('Calibration uncertainty remains material','Short-term stability is measurable. Absolute magnetic accuracy still requires an independent reference.',4)
    ax=fig.add_axes([.3,.25,.62,.49]);mean=high['mean_nt']/1000;sd=high['sd_nt']/1000;lo=high['conditional_model_low_nt']/1000;hi=high['conditional_model_high_nt']/1000
    ax.plot([mean-sd,mean+sd],[1,1],color=BLUE,lw=7,solid_capstyle='round');ax.scatter([mean],[1],color=BLUE,s=60,zorder=3)
    ax.plot([lo,hi],[0,0],color=GOLD,lw=7,solid_capstyle='round');ax.scatter([mean],[0],color=GOLD,s=60,zorder=3)
    ax.axvline(mean,color='#91a3ae',ls='--',lw=1);ax.set(yticks=[0,1],yticklabels=['Calibration resampling\nConditional model range','High-hover samples\nMean ± observed SD'],xlabel='High-hover field estimate (µT)',ylim=(-.65,1.65),xlim=(40.7,42.6));ax.grid(axis='x',alpha=.17);ax.spines['left'].set_visible(False)
    ax.text(mean,1.22,f'{mean:.2f} µT',ha='center',fontsize=19,weight='bold',color=BLUE);ax.text((lo+hi)/2,-.26,f'{lo:.2f}–{hi:.2f} µT',ha='center',fontsize=15,color=GOLD)
    footer(fig,'Flight 37 at 3.41–3.42 m. Range: conditional 95% calibration block-bootstrap envelope, 300 refits. Unknown gain and model bias excluded.')
    save(fig,'04_uncertainty')
    captions={
        '01_calibration_transfer':'A Flight 38 calibration reduced observed field spread in Flight 37 by 95%, without refitting the test flight.',
        '02_two_flight_results':'The same calibration reduced observed spread by 95% in Flight 37 and 33% in Flight 39.',
        '03_quiet_hover_distributions':'Eight independently selected quiet intervals showed 23–53 nT within-interval standard deviation.',
        '04_uncertainty':'Short-term stability exceeds current calibration certainty. Absolute accuracy requires external-reference validation.'}
    (ROOT/'captions.txt').write_text('\n\n'.join(f'{k}\n{v}' for k,v in captions.items())+'\n')
    manifest={'source':str(SOURCE.resolve()),'figures':captions,'reduction_flight37_pct':gain,'gain_convention':'determinant-one ellipsoid; unknown absolute gain','claims_excluded':['positioning/navigation demonstrated','95% interference removed','nanotesla absolute accuracy','independent field truth verified'],'input_sha256':{name:hashlib.sha256((SOURCE/name).read_bytes()).hexdigest() for name in ['flight_metrics.csv','flight_37_corrected_native.csv','flight37_quiet_totals.csv','summary.json']}}
    (ROOT/'provenance.json').write_text(json.dumps(manifest,indent=2))
    cards=''.join(f'<section><img src="{name}.png" alt="{caption}"><p>{caption}</p><a href="{name}.png">PNG</a> · <a href="{name}.svg">SVG</a></section>' for name,caption in captions.items())
    (ROOT/'index.html').write_text('<!doctype html><html lang="en"><meta charset="utf-8"><meta name="viewport" content="width=device-width,initial-scale=1"><title>F450 magnetic sensing results</title><style>body{font:16px/1.5 system-ui;background:#edf1f4;color:#173347;max-width:1200px;margin:30px auto;padding:15px}section{background:white;margin:24px 0;padding:18px;border-radius:8px}img{width:100%;height:auto}p{margin:10px 0}a{color:#187d9a}</style><body><h1>F450 magnetic sensing</h1><p>Experimental results. Flight 38 calibration tested on Flights 37 and 39.</p>'+cards+'</body></html>')
    with zipfile.ZipFile(ROOT/'investor_visuals.zip','w',zipfile.ZIP_DEFLATED) as z:
        for name in list(captions):
            for ext in ['png','svg']:z.write(ROOT/(name+'.'+ext),arcname=name+'.'+ext)
        for name in ['index.html','captions.txt','provenance.json']:z.write(ROOT/name,arcname=name)
    assert len(values)==8 and sum(map(len,values))==684 and 95<gain<96
    print(ROOT/'investor_visuals.zip')

if __name__=='__main__':main()
