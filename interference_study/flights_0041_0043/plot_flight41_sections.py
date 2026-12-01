"""Native-point zooms of requested Flight41 intervals; no refit, smoothing or detrending."""
from pathlib import Path
import hashlib,json,zipfile
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.ticker import MultipleLocator,ScalarFormatter,FormatStrFormatter

ROOT=Path(__file__).resolve().parent
OUT=ROOT/'results/flight41_sections'
PHASES=[(50.,90.),(160.,230.)]
COLOR=['#167f83','#775a98']

def exact_axis(ax,step=25):
    f=ScalarFormatter(useOffset=False);f.set_scientific(False);ax.yaxis.set_major_formatter(f)
    ax.yaxis.set_major_locator(MultipleLocator(step));ax.yaxis.set_minor_locator(MultipleLocator(5))
    ax.grid(which='major',alpha=.25);ax.grid(which='minor',axis='y',alpha=.1)
    ax.spines[['top','right']].set_visible(False)

def save(fig,name):
    fig.savefig(OUT/f'{name}.png',dpi=185,bbox_inches='tight')
    fig.savefig(OUT/f'{name}.svg',bbox_inches='tight');plt.close(fig)

def main():
    OUT.mkdir(exist_ok=True)
    plt.rcParams.update({'font.family':'DejaVu Sans','font.size':10,'figure.facecolor':'#fbfaf7','axes.facecolor':'#fbfaf7','savefig.facecolor':'#fbfaf7'})
    source=ROOT/'results/flight_41_native.csv';d=pd.read_csv(source)
    selected=[];stats=[];tile_stats=[];tiles=[]
    for (a,b),color in zip(PHASES,COLOR):
        s=d[d.t.between(a,b,inclusive='left')].copy();s['phase']=f'{a:.0f}–{b:.0f} s';selected.append(s)
        assert len(s)>1000 and s.t.is_monotonic_increasing and s.corrected_total_nt.notna().all()
        stats.append(dict(start_s=a,end_s=b,n=len(s),mean_nt=s.corrected_total_nt.mean(),sd_nt=s.corrected_total_nt.std(),
                          min_nt=s.corrected_total_nt.min(),max_nt=s.corrected_total_nt.max(),p05_nt=s.corrected_total_nt.quantile(.05),
                          p95_nt=s.corrected_total_nt.quantile(.95),height_median_m=s.height_m.median(),height_min_m=s.height_m.min(),height_max_m=s.height_m.max()))
        for left in np.arange(a,b,5):
            v=s[s.t.between(left,min(left+5,b),inclusive='left')]
            tile_stats.append(dict(phase=f'{a:.0f}–{b:.0f} s',start_s=left,end_s=min(left+5,b),n=len(v),mean_nt=v.corrected_total_nt.mean(),
                                   sd_nt=v.corrected_total_nt.std(),min_nt=v.corrected_total_nt.min(),max_nt=v.corrected_total_nt.max(),height_median_m=v.height_m.median()))
        # Fixed five-second panels expose every native point; local axes are explicitly labelled.
        parts=list(np.arange(a,b,5))
        for page,start in enumerate(range(0,len(parts),8),1):
            starts=parts[start:start+8];nr=int(np.ceil(len(starts)/2))
            fig,axes=plt.subplots(nr,2,figsize=(14,2.9*nr),squeeze=False)
            fig.subplots_adjust(left=.09,right=.985,bottom=.06,top=.91,hspace=.62,wspace=.28)
            for ax,left in zip(axes.ravel(),starts):
                v=s[s.t.between(left,min(left+5,b),inclusive='left')];y=v.corrected_total_nt
                ax.plot(v.t,y,'.-',c=color,ms=2.7,lw=.5)
                ax.set_xlim(left,left+5);ax.xaxis.set_major_locator(MultipleLocator(1))
                ax.set_ylim(np.floor((y.min()-10)/25)*25,np.ceil((y.max()+10)/25)*25)
                exact_axis(ax)
                ax.tick_params(axis='y',labelsize=8);ax.tick_params(axis='x',labelsize=9)
                ax.set(title=f'{left:.0f}–{left+5:.0f} s  |  mean {y.mean():,.1f} nT  |  SD {y.std():.1f} nT',
                       xlabel='Recording time (s)',ylabel='Corrected total (nT)')
                ax.title.set_fontsize(10)
            for ax in axes.ravel()[len(starts):]:ax.set_visible(False)
            fig.suptitle(f'Flight41 · {a:.0f}–{b:.0f} s · five-second close-ups · page {page}\nNative pairs, no smoothing; 25 nT major / 5 nT minor grid. Y limits vary between panels.',fontsize=13)
            name=f'phase_{int(a)}_{int(b)}_five_second_zooms_{page}'
            save(fig,name);tiles.append(name)
    joined=pd.concat(selected);st=pd.DataFrame(stats);ts=pd.DataFrame(tile_stats)
    joined.to_csv(OUT/'selected_native_points.csv',index=False);st.to_csv(OUT/'phase_statistics.csv',index=False);ts.to_csv(OUT/'five_second_statistics.csv',index=False)
    assert len(joined)==sum(len(v) for v in selected) and not joined.t.duplicated().any()
    fig,axes=plt.subplots(2,2,figsize=(14,7),layout='constrained',gridspec_kw={'height_ratios':[2.5,1]})
    ymin=np.floor((joined.corrected_total_nt.min()-15)/25)*25;ymax=np.ceil((joined.corrected_total_nt.max()+15)/25)*25
    for j,((a,b),s,c) in enumerate(zip(PHASES,selected,COLOR)):
        axes[0,j].plot(s.t,s.corrected_total_nt,'.-',c=c,ms=1.8,lw=.5)
        axes[0,j].set(xlim=(a,b),ylim=(ymin,ymax),ylabel='Corrected total field (nT)',title=f'{a:.0f}–{b:.0f} s · {len(s):,} pairs · SD {s.corrected_total_nt.std():.1f} nT')
        exact_axis(axes[0,j],100);axes[0,j].yaxis.set_minor_locator(MultipleLocator(25))
        axes[1,j].plot(s.t,s.height_m,c='#a06b28',lw=.8)
        axes[1,j].set(xlim=(a,b),ylim=(1.8,3.6),ylabel='Vertical clearance (m)',xlabel='Recording time (s)');axes[1,j].grid(alpha=.2)
    fig.suptitle('Flight41 · requested 50–90 s and second sustained higher-flight stretch 160–230 s\nSame absolute field scale in both panels; all native points retained.',fontsize=14)
    save(fig,'both_phases_overview')
    fig,axes=plt.subplots(1,2,figsize=(13,4.4),layout='constrained')
    edges=np.arange(np.floor(ymin/10)*10,np.ceil(ymax/10)*10+10,10)
    for ax,s,c in zip(axes,selected,COLOR):
        ax.hist(s.corrected_total_nt,bins=edges,color=c,alpha=.8)
        ax.axvline(s.corrected_total_nt.mean(),c='#666',ls='--',lw=.8)
        ax.set(title=f'{s.phase.iloc[0]} · mean {s.corrected_total_nt.mean():,.1f} nT · SD {s.corrected_total_nt.std():.1f} nT',xlabel='Corrected field (nT)',ylabel='Native pairs per 10 nT bin',xlim=(ymin,ymax))
        ax.xaxis.set_major_locator(MultipleLocator(100));ax.xaxis.set_minor_locator(MultipleLocator(25));ax.xaxis.set_major_formatter(FormatStrFormatter('%.0f'));ax.grid(axis='y',alpha=.2)
    fig.suptitle('Actual distributions include slow changes across each phase; they are not intrinsic-noise estimates',fontsize=13)
    save(fig,'phase_distributions')
    interactive=False
    try:
        import plotly.graph_objects as go
        from plotly.subplots import make_subplots
        f=make_subplots(rows=2,cols=2,row_heights=[.72,.28],shared_xaxes='columns',subplot_titles=['50–90 s','160–230 s','Range-derived height','Range-derived height'],vertical_spacing=.13)
        for j,(s,c) in enumerate(zip(selected,COLOR),1):
            f.add_trace(go.Scattergl(x=s.t,y=s.corrected_total_nt,mode='lines+markers',marker=dict(size=3),line=dict(width=.6,color=c),
                        name=s.phase.iloc[0],customdata=np.c_[s.height_m,s.discharge_a],
                        hovertemplate='t=%{x:.3f} s<br>Field=%{y:.2f} nT<br>Height=%{customdata[0]:.3f} m<br>Current=%{customdata[1]:.2f} A<extra></extra>'),row=1,col=j)
            f.add_trace(go.Scattergl(x=s.t,y=s.height_m,mode='lines',line=dict(width=1,color='#a06b28'),showlegend=False,hovertemplate='%{x:.3f} s<br>%{y:.3f} m<extra></extra>'),row=2,col=j)
            f.update_xaxes(range=list(PHASES[j-1]),title_text='Recording time (s)',row=2,col=j)
            f.update_yaxes(title_text='Total field (nT)',tickformat='.0f',range=[ymin,ymax],row=1,col=j)
            f.update_yaxes(title_text='Height (m)',row=2,col=j)
        f.update_layout(title='Flight41 native corrected readings — drag to zoom, wheel to zoom, double-click to reset',height=800,
                        template='plotly_white',showlegend=False,dragmode='zoom')
        f.write_html(OUT/'interactive.html',include_plotlyjs=True,config=dict(scrollZoom=True,displaylogo=False))
        interactive=True
    except ImportError:pass
    images=['both_phases_overview',*tiles,'phase_distributions']
    doc='<!doctype html><html lang="en"><meta charset="utf-8"><meta name="viewport" content="width=device-width,initial-scale=1"><title>Flight41 close-up phases</title><style>body{font:16px/1.6 system-ui;max-width:1400px;margin:30px auto;padding:20px;color:#24344a;background:#fbfaf7}img{width:100%}a{color:#167f83}table{border-collapse:collapse;font-size:13px}td,th{padding:8px;border-bottom:1px solid #ddd}</style><h1>Flight41: native-point phase close-ups</h1><p>50–90s as requested; second sustained higher-flight portion160–230s. Times are measured from the first disjoint pair, including pre-roll. Fixed Flight38 calibration; no extra filtering, smoothing or detrending. These are quieter-looking flight portions, not windows passing the earlier strict quiet-hover gate. Local five-second panels use25nT major and5nT minor grid spacing; their y limits vary so use printed SD to compare magnitude. Grid spacing is not sensor resolution or accuracy.</p>'
    if interactive:doc+='<p><a href="interactive.html"><b>Open interactive chart: zoom to any interval and hover over exact readings</b></a></p>'
    doc+=st.round(2).to_html(index=False,border=0)
    doc+=''.join(f'<h2>{name.replace("_"," ")}</h2><a href="{name}.png"><img src="{name}.png" alt="{name}"></a><p><a href="{name}.svg">Vector SVG</a></p>' for name in images)
    doc+='<p>The histograms include slow field changes and motion; they are not sensor-noise histograms. Within-phase SD is variation, not an absolute accuracy claim. <a href="selected_native_points.csv">Native selected samples</a> · <a href="five_second_statistics.csv">Every five-second statistic</a> · <a href="phase_statistics.csv">Phase statistics</a></p></html>'
    (OUT/'index.html').write_text(doc)
    (OUT/'provenance.json').write_text(json.dumps(dict(source=str(source.resolve()),source_sha256=hashlib.sha256(source.read_bytes()).hexdigest(),
        intervals_s=PHASES,selection='First interval user requested; second identified from sustained higher-flight portion, not from magnetic flatness.',
        no_added_filtering=True,interactive=interactive,native_samples=len(joined)),indent=2))
    with zipfile.ZipFile(OUT/'flight41_closeups.zip','w',zipfile.ZIP_DEFLATED) as z:
        for p in sorted(OUT.iterdir()):
            if p.is_file() and p.suffix!='.zip':z.write(p,p.name)
    print(st.round(3).to_string(index=False));print(ts[['start_s','end_s','mean_nt','sd_nt']].round(2).to_string(index=False));print('Interactive',interactive,'Published',OUT/'index.html')

if __name__=='__main__':main()
