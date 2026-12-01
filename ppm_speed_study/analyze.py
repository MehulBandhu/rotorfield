"""Make the figures and compact numerical tables from saved runs."""
from pathlib import Path
import json
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.ticker import ScalarFormatter

R=Path(__file__).resolve().parent
plt.rcParams.update({'font.family':'DejaVu Sans','font.size':10,'axes.spines.top':False,'axes.spines.right':False,
 'axes.titleweight':'bold','axes.labelcolor':'#243443','text.color':'#172b3a','figure.facecolor':'white',
 'axes.prop_cycle':plt.cycler(color=['#19747e','#c66c30','#5367ba','#ab4d80','#64823e'])})
COL={'Lite expected':'#19747e','Lite buffer':'#19747e','Toroid 0.5 Hz expected':'#c66c30','Toroid 0.5 Hz buffer':'#c66c30',
     'Toroid 1 Hz expected':'#5367ba','Toroid 1 Hz buffer':'#5367ba','Toroid 1 Hz best':'#5367ba',
     'Toroid 2 Hz expected':'#ab4d80','Toroid 2 Hz buffer':'#ab4d80'}
MAIN=['Lite expected','Toroid 0.5 Hz expected','Toroid 1 Hz expected','Toroid 2 Hz expected']
BUFFER=['Lite buffer','Toroid 0.5 Hz buffer','Toroid 1 Hz buffer','Toroid 2 Hz buffer']
ACQ=['Lite expected','Toroid 0.5 Hz buffer','Toroid 1 Hz buffer','Toroid 2 Hz buffer']
LABEL={'Lite expected':'Lite 0.3 nT / 4.6 s','Lite buffer':'Lite 0.5 nT / 4.6 s',
 'Toroid 0.5 Hz expected':'Toroid 0.5 Hz / 4 nT','Toroid 0.5 Hz buffer':'Toroid 0.5 Hz / 6 nT',
 'Toroid 1 Hz expected':'Toroid 1 Hz / 6 nT','Toroid 1 Hz buffer':'Toroid 1 Hz / 10 nT','Toroid 1 Hz best':'Toroid 1 Hz / 1 nT',
 'Toroid 2 Hz expected':'Toroid 2 Hz / 16 nT','Toroid 2 Hz buffer':'Toroid 2 Hz / 25 nT'}

def save(fig,name,subtitle):
    fig.set_layout_engine('constrained',rect=(0,.07,1,.93))
    fig.text(.06,.015,subtitle,fontsize=8,color='#52616b')
    fig.savefig(R/'figures'/f'{name}.png',dpi=170,bbox_inches='tight',facecolor='white')
    fig.savefig(R/'figures'/f'{name}.pdf',bbox_inches='tight',facecolor='white')
    plt.close(fig)

def lines(ax,frame,cases,x,y,fn='median',**kw):
    for c in cases:
        g=frame[frame.case==c].groupby(x)[y]
        a=g.quantile(.95) if fn=='p95' else g.mean() if fn=='mean' else g.median()
        ax.plot(a.index,a.values,label=LABEL[c],color=COL[c],marker='o',ms=4,**kw)
        if x=='speed' and y=='error_m' and fn=='median' and 'rep' in frame.columns:
            rng=np.random.default_rng(22000);lo=[];hi=[]
            for speed in a.index:
                q=frame[(frame.case==c)&(frame.speed==speed)].pivot(index='route',columns='rep',values='error_m').to_numpy()
                boot=np.median(q[rng.integers(0,len(q),(1000,len(q)))].reshape(1000,-1),axis=1)
                l,h=np.quantile(boot,[.025,.975]);lo.append(l);hi.append(h)
            ax.fill_between(a.index,lo,hi,color=COL[c],alpha=.08,linewidth=0)
    ax.grid(alpha=.18);ax.set_xlabel('Speed (m/s)' if x=='speed' else 'Distance flown (km)')

def main():
    t=pd.read_csv(R/'results/tracking.csv');a=pd.read_csv(R/'results/acquisition.csv');m=pd.read_csv(R/'results/motion.csv');s=pd.read_csv(R/'results/sensitivity.csv')
    assert len(t)==1296*7 and len(a)==336*7 and len(s)==120,(len(t),len(a),len(s))
    assert t[['error_m','r95_m']].notna().all().all()
    end=t[t.km==10].copy()
    summary=end.groupby(['case','speed']).agg(n=('error_m','size'),median_m=('error_m','median'),p95_m=('error_m',lambda x:x.quantile(.95)),
        coverage95=('covered','mean'),r95_m=('r95_m','median'),dr_median_m=('dr_error_m','median'),
        fraction_over_200=('fraction_over_200','mean'),max_error_p95_m=('max_error_m',lambda x:x.quantile(.95))).reset_index()
    summary.to_csv(R/'results/tracking_summary.csv',index=False)
    ae=a[(a.control=='normal')&(a.km==10)]
    acq=ae.groupby(['case','speed']).agg(n=('error_m','size'),median_m=('error_m','median'),p95_m=('error_m',lambda x:x.quantile(.95)),
        area95_km2=('area95_km2','median'),coverage95=('covered','mean'),declared=('declared','sum'),correct=('correct','sum'),wrong=('wrong','sum')).reset_index()
    acq.to_csv(R/'results/acquisition_summary.csv',index=False)
    # Figure 1: error tails distinguish repeatable performance from a good median.
    fig,ax=plt.subplots(2,2,figsize=(12,8.1),layout='constrained')
    for col,cases in enumerate([MAIN,BUFFER]):
        lines(ax[0,col],end,cases,'speed','error_m');lines(ax[1,col],end,cases,'speed','error_m','p95')
        ax[0,col].set_title('Expected-range upper end' if col==0 else 'Engineering buffer cases')
        ax[0,col].set_ylabel('Median position error (m)');ax[1,col].set_ylabel('95th percentile of position error (m)')
        for r in range(2):ax[r,col].set_ylim(bottom=0)
        ax[0,col].legend(fontsize=8)
    fig.suptitle('SIMULATION | PPM speed comparison on GSI Block-8 at 80 m',fontsize=15)
    save(fig,'01_error_vs_speed','24 flights per point; shading: 95% route-bootstrap interval for median. Last reading before 10 km. Toroid hardware is unbuilt.')
    # Figure 2: distance trajectories and confidence reliability.
    fig,ax=plt.subplots(1,3,figsize=(13,4.7),layout='constrained')
    for speed,ls in [(15.,'-'),(60.,'--')]:
        for c in ['Lite expected','Toroid 1 Hz buffer']:
            g=t[(t.speed==speed)&(t.case==c)].groupby('km').error_m.median()
            ax[0].plot(g.index,g.values,ls,marker='o',ms=3,color=COL[c],label=f'{LABEL[c]}, {speed:g} m/s')
    ax[0].set_ylabel('Median position error (m)');ax[0].set_xlabel('Distance flown (km)');ax[0].legend(fontsize=7)
    lines(ax[1],end,BUFFER,'speed','covered','mean');ax[1].axhline(.95,color='#444444',ls=':',label='Nominal 95%');ax[1].set_ylim(0,1.04);ax[1].set_ylabel('Fraction inside reported 95% radius')
    lines(ax[2],end,BUFFER,'speed','fraction_over_200','mean');ax[2].set_ylabel('Mean flight fraction with error >200 m');ax[2].set_ylim(bottom=0)
    for p in ax:p.grid(alpha=.18)
    fig.suptitle('SIMULATION | Error versus distance and honesty of confidence',fontsize=14)
    save(fig,'02_tracking_reliability','Known start: 50 m standard deviation per axis; speed-aided dead reckoning. Coverage is empirical, not guaranteed.')
    # Figure 3: posterior narrowing vs distance/readings, no claims of monotonic truth.
    normal=a[(a.control=='normal')&(a.speed==25.)]
    fig,ax=plt.subplots(1,3,figsize=(13,4.7),layout='constrained')
    for c in ACQ:
        g=normal[normal.case==c].groupby('km').agg(area=('area95_km2','median'),readings=('readings','median'),error=('error_m','median'))
        ax[0].plot(g.index,g.area,marker='o',color=COL[c],label=LABEL[c]);ax[1].plot(g.readings,g.area,marker='o',color=COL[c]);ax[2].plot(g.index,g.error,marker='o',color=COL[c])
    ax[0].set_yscale('log');ax[1].set_yscale('log');ax[1].set_xscale('log')
    ax[0].set_xlabel('Distance flown (km)');ax[1].set_xlabel('Readings accumulated');ax[2].set_xlabel('Distance flown (km)')
    ax[0].set_ylabel('Median 95% possible-location area (km²)');ax[1].set_ylabel('Median 95% area (km²)');ax[2].set_ylabel('Median position error (m)')
    ax[0].legend(fontsize=7)
    for p in ax:p.grid(alpha=.18)
    fig.suptitle('SIMULATION | How the possible-location region shrinks at 25 m/s',fontsize=14)
    save(fig,'03_posterior_narrowing','12 routes; uniform 4 x 4 km prior; exact relative motion (optimistic); 50 m posterior cells limit precision and confidence coverage.')
    # Figure 4: temporal/spatial sampling and physical motion effects.
    fig,ax=plt.subplots(2,2,figsize=(12,8),layout='constrained')
    lines(ax[0,0],m,MAIN,'speed','spacing_m');ax[0,0].set_ylabel('Distance between readings (m)')
    lines(ax[0,1],m,MAIN,'speed','late_tag_error_m');ax[0,1].set_ylabel('Along-track offset from late timestamp (m)')
    lines(ax[1,0],m,MAIN,'speed','average_minus_mid_rms_nT');ax[1,0].set_ylabel('Record average - midpoint field, RMS (nT)')
    lines(ax[1,1],m,MAIN,'speed','early_minus_average_rms_nT');ax[1,1].set_ylabel('Early-weighted - uniform average, RMS (nT)')
    ax[0,0].legend(fontsize=8);fig.suptitle('SIMULATION | What speed changes inside and between readings',fontsize=14)
    save(fig,'04_motion_and_timing','Native-map and unresolved-field model; median over 12 routes. Early weighting is a sensitivity proxy, not a measured FID estimator.')
    # Figure 5: visually show a fixed route, chosen before results (route 0).
    post=np.load(R/'results/posteriors.npz');fig,ax=plt.subplots(2,4,figsize=(12,6.7),layout='constrained')
    stages=[0,1,4,6]
    for row,ci in enumerate([0,6]):
        w=post[f'r0_c{ci}'];ox=post['r0_ox'];oy=post['r0_oy']
        for col,j in enumerate(stages):
            p=w[j];idx=np.argsort(p)[::-1];h=idx[np.cumsum(p[idx])<=.95]
            if not len(h):h=idx[:1]
            ax[row,col].scatter(ox*1000,oy*1000,c=np.log10(np.maximum(p,1e-12)),s=3,vmin=-8,vmax=0,cmap='magma',rasterized=True)
            ax[row,col].scatter(0,0,marker='+',s=65,c='#22ddbb',linewidth=1.5,label='True offset')
            ax[row,col].set_title(f'{LABEL[ACQ[0] if ci==0 else ACQ[2]]}\n{[.5,1,5,10][col]:g} km',fontsize=9)
            ax[row,col].set_xlim(-2200,2200);ax[row,col].set_ylim(-2200,2200);ax[row,col].set_aspect('equal')
            ax[row,col].set_xlabel('East offset error (m)')
            if col==0:ax[row,col].set_ylabel('North offset error (m)')
    fig.suptitle('SIMULATION | One fixed route: posterior probability over starting position',fontsize=14)
    save(fig,'05_posterior_maps','Route 0, 25 m/s; each panel uses the same log probability scale (-8 to 0). Green cross: truth. Prior width: 4 km.')
    # Figure 6: rate/noise tradeoff, all nine cases.
    fig,ax=plt.subplots(1,2,figsize=(12,4.8),layout='constrained')
    for speed in [15.,60.]:
        q=summary[summary.speed==speed].set_index('case').reindex(list(LABEL))
        ax[0].plot(np.arange(len(q)),q.median_m,marker='o',label=f'{speed:g} m/s')
        ax[1].plot(np.arange(len(q)),q.p95_m,marker='o',label=f'{speed:g} m/s')
    for p in ax:p.set_xticks(np.arange(len(LABEL)),[LABEL[c] for c in LABEL],rotation=65,ha='right',fontsize=7);p.grid(alpha=.18);p.legend()
    ax[0].set_ylabel('Median position error (m)');ax[1].set_ylabel('95th percentile position error (m)')
    fig.suptitle('SIMULATION | Faster sampling does not guarantee a better result',fontsize=14)
    save(fig,'06_rate_noise_tradeoff','Same 12 routes and two spatial-error realizations. Rates 0.5 and 2 Hz use assumed timing splits; all toroid noise is predicted.')
    fig,ax=plt.subplots(1,2,figsize=(12,4.7),layout='constrained')
    for c in MAIN:
        q=m[m.case==c].groupby('speed')
        left=q.coherence_below_09.max()*100
        right=q.coherence_p05.min()
        ax[0].plot(left.index,left.values,marker='o',color=COL[c],label=LABEL[c])
        ax[1].plot(right.index,right.values,marker='o',color=COL[c])
    ax[0].set_ylabel('Worst-route windows with coherence <0.9 (%)')
    ax[1].set_ylabel('Worst-route fifth-percentile coherence')
    ax[0].legend(fontsize=8);ax[0].set_ylim(bottom=0);ax[1].set_ylim(0,1.02)
    for p in ax:p.set_xlabel('Speed (m/s)');p.grid(alpha=.18)
    fig.suptitle('SIMULATION | Long recordings are more exposed to field-change chirp',fontsize=14)
    save(fig,'07_fid_coherence','Constant-frequency fit to integrated phase; diagnostic only. A 0.9 coherence threshold is not a measured reading-failure law.')
    # Save exact data for concise report authoring and independent arithmetic checks.
    digest={'tracking_flights':1296,'acquisition_sequences':336,'sensitivity_flights':120,
      'tracking':summary.round(5).to_dict('records'),'acquisition':acq.round(5).to_dict('records'),
      'shuffled_controls':a[(a.control=='shuffled')&(a.km==10)].groupby('case').agg(n=('wrong','size'),declared=('declared','sum'),wrong=('wrong','sum')).to_dict('index'),
      'sensitivity':s.groupby(['case','speed','variant']).agg(median_m=('error_m','median'),p95_m=('error_m',lambda x:x.quantile(.95)),coverage=('covered','mean')).reset_index().round(4).to_dict('records')}
    (R/'results/summary.json').write_text(json.dumps(digest,indent=2))
    rng=np.random.default_rng(23000);paired=[]
    for speed in sorted(end.speed.unique()):
        base=end[(end.speed==speed)&(end.case=='Lite expected')].pivot(index='route',columns='rep',values='error_m').to_numpy()
        ix=rng.integers(0,len(base),(2000,len(base)))
        for c in BUFFER[1:]:
            other=end[(end.speed==speed)&(end.case==c)].pivot(index='route',columns='rep',values='error_m').to_numpy()
            diff=np.median(other[ix].reshape(2000,-1),axis=1)-np.median(base[ix].reshape(2000,-1),axis=1)
            low,high=np.quantile(diff,[.025,.975])
            paired.append(dict(speed=speed,case=c,median_difference_m=np.median(other)-np.median(base),ci_low_m=low,ci_high_m=high))
    pd.DataFrame(paired).to_csv(R/'results/paired_comparisons.csv',index=False)
    print(summary.round(2).to_string(index=False))
    print('\nAcquisition\n',acq.round(3).to_string(index=False))
    print('\nControls',digest['shuffled_controls'])

if __name__=='__main__':main()
