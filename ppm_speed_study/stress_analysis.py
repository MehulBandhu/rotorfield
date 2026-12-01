"""Summarize the complete 100-trial stress ensembles and render the figures."""
from pathlib import Path
import json
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from analyze import COL,LABEL,BUFFER
from stress import ROOT,SCENARIOS,CASES

def read_trials(folder):
    files=sorted((ROOT/folder).glob('trial_*.csv'))
    assert len(files)==100,(folder,len(files))
    out=pd.concat([pd.read_csv(p) for p in files],ignore_index=True)
    assert out.trial.nunique()==100
    return out

def cluster_ci(q,value='error_m',quantile=.95):
    # Preserve all 8-9 stochastic repetitions of each route in a sampled cluster.
    groups=[g[value].to_numpy(float) for _,g in q.groupby('route')]
    a=np.full((len(groups),max(map(len,groups))),np.nan)
    for i,g in enumerate(groups):a[i,:len(g)]=g
    rng=np.random.default_rng(20261127);ix=rng.integers(0,len(groups),(1000,len(groups)))
    vals=np.nanquantile(a[ix],quantile,axis=(1,2));return np.quantile(vals,[.025,.975])

def save(fig,name,caption):
    fig.set_layout_engine('constrained',rect=(0,.085,1,.915));fig.text(.055,.015,caption,fontsize=8,color='#52616b')
    for ext in ['png','pdf']:fig.savefig(ROOT/'figures'/f'{name}.{ext}',dpi=170,bbox_inches='tight',facecolor='white')
    plt.close(fig)

def main():
    t=pd.concat([read_trials('tracking'),read_trials('tracking_set2_dropout')],ignore_index=True);a=read_trials('acquisition');st=pd.concat([read_trials('stops'),read_trials('continuous_kinematic')],ignore_index=True)
    assert len(t)==33600*8 and len(a)==1600*8 and len(st)==7200,(len(t),len(a),len(st))
    end=t[t.score=='mission_end'];last=t[t.score=='last_attempt']
    assert end.groupby(['scenario','case','speed']).size().eq(100).all()
    sums=[]
    for (sc,c,v),q in end.groupby(['scenario','case','speed']):
        lo,hi=cluster_ci(q);ml,mh=cluster_ci(q,quantile=.5)
        sums.append(dict(scenario=sc,case=c,speed=v,n=len(q),median_m=q.error_m.median(),median_ci_low=ml,median_ci_high=mh,
            p95_m=q.error_m.quantile(.95),p95_ci_low=lo,p95_ci_high=hi,coverage=q.covered.mean(),r95_m=q.r95_m.median(),
            dr_median_m=q.dr_error_m.median(),dr_p95_m=q.dr_error_m.quantile(.95),
            over200=(q.error_m>200).mean(),confident_wrong=((q.error_m>200)&(q.r95_m<200)).mean(),
            median_max_error_m=q.max_error_m.median(),p95_max_error_m=q.max_error_m.quantile(.95),
            mean_fraction_over200=q.fraction_time_over200.mean(),valid_readings=q.valid_readings.median(),
            good_per_km=q.valid_readings_per_km.median(),median_max_gap_m=q.max_reading_gap_m.median()))
    summary=pd.DataFrame(sums);summary.to_csv(ROOT/'results/tracking_summary.csv',index=False)
    dr=pd.read_csv(ROOT/'results/dr_reference.csv');drrows=[]
    e=end.copy();e['aiding']=np.where(e.scenario.isin(['set2','combined','set2_drop30']),'set2','nominal')
    joined=e.merge(dr,on=['trial','speed','aiding'],suffixes=('_mag','_reference'),validate='many_to_one')
    assert np.allclose(joined.dr_error_m,joined.error_m_reference,atol=1e-7)
    for (grade,v),q in dr.groupby(['aiding','speed']):
        lo,hi=cluster_ci(q)
        drrows.append(dict(aiding=grade,speed=v,n=len(q),median_m=q.error_m.median(),p95_m=q.error_m.quantile(.95),p95_ci_low=lo,p95_ci_high=hi,
            coverage=q.ellipse_covered.mean(),semimajor95_m=q.ellipse_semimajor95_m.median(),median_max_error_m=q.max_error_m.median(),fraction_over200=q.fraction_time_over200.mean()))
    pd.DataFrame(drrows).to_csv(ROOT/'results/dr_reference_summary.csv',index=False)
    epoch=last.groupby(['scenario','case','speed']).agg(n=('trial','size'),reading_time_s=('time_s','median'),reading_error_m=('error_m','median'),availability_error_m=('availability_error_m','median'),
        dr_reading_error_m=('dr_error_m','median'),dr_availability_error_m=('dr_availability_error_m','median')).reset_index()
    lag={c[0]:c[1]-c[2]-c[3]/2 for c in CASES};epoch['availability_time_s']=epoch.reading_time_s+epoch.case.map(lag)
    epoch.to_csv(ROOT/'results/epoch_comparison.csv',index=False)
    asums=[]
    for (c,grade,prior),q in a[a.score=='mission_end'].groupby(['case','aiding','prior']):
        assert len(q)==100
        asums.append(dict(case=c,aiding=grade,prior=prior,n=len(q),median_m=q.error_m.median(),p95_m=q.error_m.quantile(.95),
            declared=int(q.declared.sum()),correct=int(q.correct.sum()),wrong=int(q.wrong.sum()),coverage=q.covered.mean(),
            median_area_km2=q.area95_km2.median(),boundary_mass=q.boundary_mass.median(),valid_prior_area_km2=q.valid_prior_area_km2.median(),
            ever_declared=int(a[(a.case==c)&(a.aiding==grade)&(a.prior==prior)].groupby('trial').declared.any().sum())))
    ac=pd.DataFrame(asums);ac.to_csv(ROOT/'results/acquisition_summary.csv',index=False)
    stsum=st.groupby(['case','speed','mode']).agg(n=('trial','size'),median_m=('error_m','median'),p95_m=('error_m',lambda x:x.quantile(.95)),
        coverage=('covered','mean'),distance_km=('distance_km','median'),time_s=('time_s','median'),readings=('valid_readings','median'),
        dr_median_m=('dr_error_m','median'),peak_speed=('peak_speed_m_s','median')).reset_index()
    stsum.to_csv(ROOT/'results/stop_summary.csv',index=False)
    # A baseline accompanies every case; check identical truth/aiding where appropriate.
    for grade,scenarios in [('nominal',[x for x in SCENARIOS+['stationary'] if x not in ['set2','combined']]),('set2',['set2','combined','set2_drop30'])]:
        for _,q in end[end.scenario.isin(scenarios)].groupby(['trial','speed','case']):assert np.ptp(q.dr_error_m.to_numpy())<1e-8
        for _,q in end[end.scenario==scenarios[0]].groupby(['trial','speed']):assert np.ptp(q.dr_error_m.to_numpy())<1e-8

    styles={'nominal':('-', 'nominal'),'drop10':('--','10% missing'),'drop30':(':','30% missing'),'turn_blackout':('-.','two turn blackouts')}
    colors=['#19747e','#cf8a2e','#ab4d80','#5367ba']
    fig,axes=plt.subplots(2,2,figsize=(12,8),layout='constrained')
    for ax,c in zip(axes.ravel(),BUFFER):
        for color,(sc,(ls,label)) in zip(colors,styles.items()):
            q=summary[(summary.case==c)&(summary.scenario==sc)].sort_values('speed')
            ax.plot(q.speed,q.median_m,ls,marker='o',ms=4,color=color,label=label)
        dr=summary[(summary.case==c)&(summary.scenario=='nominal')].sort_values('speed');ax.plot(dr.speed,dr.dr_median_m,color='#8b9399',ls='--',label='dead reckoning only')
        ax.set_title(LABEL[c]);ax.set_xlabel('Speed (m/s)');ax.set_ylabel('Median error at 10 km / mission deadline (m)');ax.grid(alpha=.18);ax.set_ylim(bottom=0)
    axes[0,0].legend(fontsize=7)
    fig.suptitle('SIMULATION | How lost readings affect magnetic tracking',fontsize=14)
    save(fig,'01_dropouts','100 trials per point; same routes, spatial truth and aiding. Turn blackout: two 500 m windows. Original nominal aiding grade.')

    fig,axes=plt.subplots(1,2,figsize=(12,4.9),layout='constrained')
    for c in BUFFER:
        for sc,marker in [('nominal','o'),('drop30','s')]:
            q=summary[(summary.case==c)&(summary.scenario==sc)].sort_values('speed')
            spacing=1000/q.good_per_km
            axes[0].plot(spacing,q.median_m,marker=marker,color=COL[c],ls='-' if sc=='nominal' else '--',label=LABEL[c] if sc=='nominal' else None)
            axes[1].plot(q.median_max_gap_m,q.p95_m,marker=marker,color=COL[c],ls='-' if sc=='nominal' else '--')
    axes[0].set_xlabel('Distance / valid reading count (m)');axes[0].set_ylabel('Median endpoint error (m)');axes[0].legend(fontsize=7)
    axes[1].set_xlabel('Median largest gap without a reading (m)');axes[1].set_ylabel('Empirical endpoint p95 error (m)')
    for ax in axes:ax.grid(alpha=.18)
    fig.suptitle('SIMULATION | Does error rise when good readings become sparse?',fontsize=14)
    save(fig,'02_spacing','Solid/circles: nominal; dashed/squares: 30% missing. Sensors have different noise; this is not a pure sampling-law fit.')

    names=['nominal','rotation5','rotation20','field_x2','outliers10','gradient072','no_base','set2','combined']
    short=['Nominal','Rotation 5','Rotation 20','Field x2','10% outliers','Exponent .72','No base','Sensor set 2','Combined']
    fig,axes=plt.subplots(1,2,figsize=(13,5.8),layout='constrained')
    for c in BUFFER:
        q=summary[(summary.case==c)&(summary.speed==60)].set_index('scenario').reindex(names)
        axes[0].plot(range(len(names)),q.median_m,marker='o',ms=4,color=COL[c],label=LABEL[c]);axes[1].plot(range(len(names)),q.coverage,marker='o',ms=4,color=COL[c])
    for ax in axes:ax.set_xticks(range(len(names)),short,rotation=40,ha='right',fontsize=8);ax.grid(alpha=.18)
    axes[0].set_ylabel('Median endpoint error (m)');axes[0].legend(fontsize=7);axes[1].set_ylabel('Empirical coverage of nominal 95% radius');axes[1].axhline(.95,ls=':',color='#444444');axes[1].set_ylim(0,1.03)
    fig.suptitle('SIMULATION | Model mismatch and confidence at 60 m/s',fontsize=14)
    save(fig,'03_mismatch','Truth alone changes in magnetic mismatch runs. Set 2 changes aiding and its estimator prior. Rotation is a projected head-motion stress.')

    fig,axes=plt.subplots(1,2,figsize=(12,4.9),layout='constrained')
    for c in BUFFER:
        for sc,ls in [('nominal','-'),('set2','--')]:
            q=summary[(summary.case==c)&(summary.scenario==sc)].sort_values('speed')
            axes[0].plot(q.speed,q.dr_median_m,ls,color=COL[c],marker='o',ms=3,label=LABEL[c] if sc=='nominal' else None)
            axes[1].plot(q.speed,q.median_m,ls,color=COL[c],marker='o',ms=3)
    axes[0].set_ylabel('Dead-reckoning-only median error (m)');axes[1].set_ylabel('Magnetic-tracking median error (m)')
    for ax in axes:ax.set_xlabel('Speed (m/s)');ax.grid(alpha=.18)
    axes[0].legend(fontsize=7);fig.suptitle('SIMULATION | Original aiding versus the small-drone ground-speed sensor set',fontsize=14)
    save(fig,'04_aiding','Solid: nominal 1% model; dashed: 2 deg bias, 1 deg wander, 2% scale and 0.3 m/s ground-velocity noise. Drift is measured, not forced to 2.3%.')

    fig,axes=plt.subplots(1,2,figsize=(12,4.9),layout='constrained')
    for c in BUFFER:
        for mode,ls in [('stop200','-'),('stop_original','--')]:
            q=stsum[(stsum.case==c)&(stsum['mode']==mode)].sort_values('speed')
            axes[0].plot(q.speed,q.distance_km,ls,marker='o',ms=3,color=COL[c],label=LABEL[c] if mode=='stop200' else None)
            axes[1].plot(q.speed,q.median_m,ls,marker='o',ms=3,color=COL[c])
        q=stsum[(stsum.case==c)&(stsum['mode']=='accelerated')].sort_values('speed')
        axes[1].plot(q.speed,q.median_m,':',marker='s',ms=3,color=COL[c])
    kin=stsum[(stsum.case==BUFFER[0])&(stsum['mode']=='accelerated')].sort_values('speed');axes[0].plot(kin.speed,kin.distance_km,color='#333333',ls=':',label='continuous, same acceleration')
    axes[0].set_ylabel('Ground covered at equal mission time (km)')
    axes[1].set_ylabel('Median error at equal mission time (m)')
    for ax in axes:ax.set_xlabel('Requested cruise speed (m/s)');ax.grid(alpha=.18)
    axes[0].legend(fontsize=7);fig.suptitle('SIMULATION | Stopping costs mission progress',fontsize=14)
    save(fig,'05_stop_and_go','Solid: 200 m stops; dashed: v x cycle stops; dotted: continuous from rest. Acceleration 2 m/s2; full-cycle dwell. 100 trials per case.')

    fig,axes=plt.subplots(1,2,figsize=(12,5.1),layout='constrained')
    x=np.arange(4);width=.18
    for j,(grade,prior,color) in enumerate([('nominal','inside','#19747e'),('set2','inside','#5367ba'),('nominal','outside','#c66c30'),('set2','outside','#ab4d80')]):
        q=ac[(ac.aiding==grade)&(ac.prior==prior)].set_index('case').reindex(BUFFER)
        axes[0].bar(x+(j-1.5)*width,q.declared,width,color=color,label=f'{grade}, truth {prior}')
        axes[1].bar(x+(j-1.5)*width,q.wrong,width,color=color)
    for ax in axes:ax.set_xticks(x,[LABEL[c] for c in BUFFER],rotation=25,ha='right',fontsize=8);ax.set_ylim(0,100);ax.grid(axis='y',alpha=.18)
    axes[0].set_ylabel('Declared endpoint fixes / 100 trials');axes[1].set_ylabel('Endpoint fixes >200 m from truth / 100')
    axes[0].legend(fontsize=7);fig.suptitle('SIMULATION | Regional search with an imperfect dead-reckoned path',fontsize=14)
    save(fig,'06_regional_acquisition','25 m/s; full 20 x 20 km translation grid, 50 m cells. Any outside-prior acceptance is a failed exclusion control, even if endpoint error happens to be small.')

    fig,axes=plt.subplots(1,2,figsize=(12,4.9),layout='constrained')
    for c in BUFFER:
        q=summary[(summary.case==c)&(summary.scenario=='drop30')].sort_values('speed')
        axes[0].errorbar(q.speed,q.p95_m,yerr=np.vstack([np.maximum(0,q.p95_m-q.p95_ci_low),np.maximum(0,q.p95_ci_high-q.p95_m)]),marker='o',capsize=3,color=COL[c],label=LABEL[c])
        q=last[(last.case==c)&(last.scenario=='drop30')].groupby('speed')
        re=q.error_m.median();av=q.availability_error_m.median();axes[1].plot(re.index,av-re,marker='o',color=COL[c])
    axes[0].set_ylabel('Endpoint error p95 and bootstrap interval (m)');axes[1].set_ylabel('Median availability error - midpoint error (m)')
    for ax in axes:ax.set_xlabel('Speed (m/s)');ax.grid(alpha=.18)
    axes[0].legend(fontsize=7);fig.suptitle('SIMULATION | Tail uncertainty and the time at which error is scored',fontsize=14)
    save(fig,'07_tails_and_epochs','30% dropout case; 100 trials per point and 12 route clusters. Deadline scores are predictions after the last available observation.')

    fig,axes=plt.subplots(1,2,figsize=(12,4.9),layout='constrained')
    for c in BUFFER:
        for sc,ls in [('set2','-'),('set2_drop30','--')]:
            q=summary[(summary.case==c)&(summary.scenario==sc)].sort_values('speed')
            axes[0].plot(q.speed,q.median_m,ls,color=COL[c],marker='o',ms=3,label=LABEL[c] if sc=='set2' else None)
            axes[1].plot(q.speed,q.p95_m,ls,color=COL[c],marker='o',ms=3)
    axes[0].set_ylabel('Median endpoint error (m)');axes[1].set_ylabel('Empirical endpoint p95 error (m)')
    for ax in axes:ax.set_xlabel('Speed (m/s)');ax.grid(alpha=.18)
    axes[0].legend(fontsize=7);fig.suptitle('SIMULATION | Missing readings with the stronger aiding errors',fontsize=14)
    save(fig,'08_dropouts_set2','Sensor set 2: solid lines retain all readings; dashed lines lose 30%. Magnetic mismatch and rotation remain nominal. 100 trials per case.')

    info={'tracking_flights':33600,'stop_missions':4800,'continuous_controls':2400,'regional_searches':1600,'trials_per_case':100,'distinct_routes':12,
          'tracking_rows':len(t),'acquisition_rows':len(a),'stop_rows':len(st),'summary':summary.round(5).to_dict('records'),
          'acquisition':ac.round(5).to_dict('records'),'stops':stsum.round(5).to_dict('records')}
    (ROOT/'results/summary.json').write_text(json.dumps(info,indent=2))
    print(summary[(summary.speed==60)&summary.scenario.isin(['nominal','drop30','set2','combined'])].round(2).to_string(index=False))
    print('\nREGIONAL SEARCH\n',ac.round(3).to_string(index=False))

if __name__=='__main__':main()
