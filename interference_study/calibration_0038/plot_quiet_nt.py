"""Individual native samples and empirical distributions in full nT units."""
import json
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.ticker import MultipleLocator,ScalarFormatter
from analyze import ROOT,OUT,apply


def integer_field_axis(axis,which='y'):
    target=axis.yaxis if which=='y' else axis.xaxis
    target.set_major_locator(MultipleLocator(25))
    fmt=ScalarFormatter(useOffset=False);fmt.set_scientific(False);target.set_major_formatter(fmt)


def draw_row(axes,s,r):
    t=s.t.to_numpy();b=s.corrected_nt.to_numpy();mean=b.mean();sd=b.std(ddof=1)
    ax,hist=axes
    ax.axhspan(mean-sd,mean+sd,color='#78a58b',alpha=.17,label='Mean ±1 SD')
    ax.axhline(mean,color='#39694d',ls='--',lw=1)
    ax.plot(t,b,'o-',markersize=3,lw=.65,color='#21618d')
    ax.set(xlim=(r.start_s,r.end_s),ylabel='Corrected total field (nT)',xlabel='Recording time (s)',
           title=f'{int(r.start_s)}–{int(r.end_s)} s · h≈{r.height_m:.2f} m · mean {mean:.1f} nT · SD {sd:.1f} nT')
    ax.set_ylim(np.floor((b.min()-12)/25)*25,np.ceil((b.max()+12)/25)*25)
    integer_field_axis(ax);ax.xaxis.set_major_locator(MultipleLocator(.5))
    edges=np.arange(np.floor(b.min()/10)*10,np.ceil(b.max()/10)*10+10.1,10)
    hist.hist(b,bins=edges,color='#4f88aa',alpha=.8,edgecolor='white')
    hist.axvspan(mean-sd,mean+sd,color='#78a58b',alpha=.17)
    hist.axvline(mean,color='#39694d',ls='--',lw=1)
    hist.set(xlabel='Corrected total field (nT)',ylabel='Sample count',title=f'Empirical distribution · N={len(b)} · 10 nT bins')
    integer_field_axis(hist,'x')
    for a in axes:a.grid(alpha=.2)


def main():
    dest=OUT/'quiet_nt';dest.mkdir(exist_ok=True)
    d=pd.read_csv(OUT/'flight_37_disjoint_pairs.csv');q=pd.read_csv(OUT/'quiet_totals.csv').query('flight == 37')
    w=np.array(json.loads((OUT/'models.json').read_text())['ellipsoid']['parameters'])
    d['corrected_nt']=1000*apply(d[['bx_ut','by_ut','bz_ut']].to_numpy(),w,'ellipsoid')
    samples=[];stats=[]
    for r in q.itertuples():
        s=d[d.t.between(r.start_s,r.end_s,inclusive='left')][['t','corrected_nt']].copy()
        s['window_start_s']=r.start_s;s['deviation_from_window_mean_nt']=s.corrected_nt-s.corrected_nt.mean()
        assert len(s)==r.samples and np.isclose(s.corrected_nt.mean(),1000*r.corrected_mean_ut)
        assert np.isclose(s.corrected_nt.std(),1000*r.corrected_sd_ut)
        samples.append(s)
        b=s.corrected_nt
        stats.append(dict(start_s=r.start_s,end_s=r.end_s,height_m=r.height_m,samples=len(s),mean_nt=b.mean(),median_nt=b.median(),sd_nt=b.std(),min_nt=b.min(),max_nt=b.max(),peak_to_peak_nt=b.max()-b.min(),p05_nt=b.quantile(.05),p95_nt=b.quantile(.95)))
        fig,axes=plt.subplots(1,2,figsize=(13,3.7),layout='constrained',gridspec_kw={'width_ratios':[1.4,1]})
        draw_row(axes,s,r)
        fig.supxlabel('Native disjoint SET/RESET pairs; no additional smoothing or detrending. Spread is not absolute accuracy.',fontsize=9)
        fig.savefig(dest/f'quiet_{int(r.start_s)}_{int(r.end_s)}_nt.png',dpi=180);plt.close(fig)
    for part in range(2):
        fig,ax=plt.subplots(4,2,figsize=(14,13),layout='constrained',gridspec_kw={'width_ratios':[1.4,1]})
        for row,k in enumerate(range(part*4,part*4+4)):
            draw_row(ax[row],samples[k],list(q.itertuples())[k])
        fig.suptitle(f'Flight 37 — quiet-zone samples and distributions in nT ({part+1}/2)',fontsize=16)
        fig.supxlabel('Dots are every retained sample; dashed line = mean; green band = ±1 SD. No extra smoothing or detrending.',fontsize=10)
        fig.savefig(dest/f'quiet_nt_part_{part+1}.png',dpi=160);plt.close(fig)
    all_samples=pd.concat(samples);all_samples.to_csv(dest/'quiet_samples_nt.csv',index=False)
    table=pd.DataFrame(stats);table.to_csv(dest/'distribution_statistics_nt.csv',index=False)
    rng=np.random.default_rng(37)
    fig,ax=plt.subplots(figsize=(13,5),layout='constrained')
    values=[s.deviation_from_window_mean_nt.to_numpy() for s in samples]
    ax.boxplot(values,positions=np.arange(1,9),widths=.5,whis=(5,95),showfliers=False,medianprops={'color':'#244e37'},boxprops={'color':'#21618d'})
    for k,v in enumerate(values):ax.scatter(k+1+rng.uniform(-.14,.14,len(v)),v,s=9,alpha=.45,color='#327aa2')
    ax.axhline(0,color='black',lw=.7)
    ax.set(xticks=np.arange(1,9),xticklabels=[f'{int(r.start_s)}–{int(r.end_s)} s' for r in q.itertuples()],ylabel='Corrected field − each window mean (nT)',xlabel='Quiet interval',title='Quiet-zone distributions compared on one nT scale')
    ax.yaxis.set_major_locator(MultipleLocator(25));ax.grid(axis='y',alpha=.2)
    fig.supxlabel('Boxes = middle 50%; whiskers = 5th–95th percentiles; dots = all samples. Only each window mean is subtracted.',fontsize=10)
    fig.savefig(dest/'centered_distribution_comparison.png',dpi=170);plt.close(fig)
    print(table.round(2).to_string(index=False))

if __name__=='__main__':main()
