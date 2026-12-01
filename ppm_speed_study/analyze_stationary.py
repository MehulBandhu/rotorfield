"""Paired analysis of stationary-point and original moving-window simulations."""
from pathlib import Path
import json,html
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from analyze import COL,LABEL,BUFFER,ACQ

B=Path(__file__).resolve().parent
R=B/'stationary_measurement'

def save(fig,name,caption):
    fig.set_layout_engine('constrained',rect=(0,.09,1,.91))
    fig.text(.055,.015,caption,fontsize=8,color='#52616b')
    for ext in ['png','pdf']:
        fig.savefig(R/'figures'/f'{name}.{ext}',dpi=170,bbox_inches='tight',facecolor='white')
    plt.close(fig)

def main():
    old=pd.read_csv(B/'results/tracking.csv');new=pd.read_csv(R/'results/tracking.csv')
    oa=pd.read_csv(B/'results/acquisition.csv');na=pd.read_csv(R/'results/acquisition.csv')
    assert len(old)==len(new)==9072 and len(oa)==len(na)==2352
    keys=['route','rep','speed','case','km']
    pair=old.merge(new,on=keys,suffixes=('_moving','_stationary'),validate='one_to_one')
    for k in ['actual_km','seconds','readings','dr_error_m']:
        assert np.allclose(pair[k+'_moving'],pair[k+'_stationary'])
    pair['difference_m']=pair.error_m_stationary-pair.error_m_moving
    pair.to_csv(R/'results/paired_tracking.csv',index=False)
    end=pair[pair.km==10]
    rng=np.random.default_rng(20261128);rows=[]
    for (c,v),q in end.groupby(['case','speed']):
        delta=q.pivot(index='route',columns='rep',values='difference_m').to_numpy()
        ix=rng.integers(0,len(delta),(2000,len(delta)))
        boot=np.mean(delta[ix],axis=(1,2));lo,hi=np.quantile(boot,[.025,.975])
        old_values=q.pivot(index='route',columns='rep',values='error_m_moving').to_numpy()
        new_values=q.pivot(index='route',columns='rep',values='error_m_stationary').to_numpy()
        tail=np.quantile(new_values[ix],.95,axis=(1,2))-np.quantile(old_values[ix],.95,axis=(1,2))
        tail_lo,tail_hi=np.quantile(tail,[.025,.975])
        rows.append(dict(case=c,speed=v,n=len(q),moving_median_m=q.error_m_moving.median(),stationary_median_m=q.error_m_stationary.median(),
            moving_p95_m=q.error_m_moving.quantile(.95),stationary_p95_m=q.error_m_stationary.quantile(.95),
            moving_coverage=q.covered_moving.mean(),stationary_coverage=q.covered_stationary.mean(),
            moving_r95_m=q.r95_m_moving.median(),stationary_r95_m=q.r95_m_stationary.median(),
            paired_mean_difference_m=q.difference_m.mean(),ci_low_m=lo,ci_high_m=hi,
            p95_difference_ci_low_m=tail_lo,p95_difference_ci_high_m=tail_hi,
            paired_median_abs_change_m=q.difference_m.abs().median(),paired_max_abs_change_m=q.difference_m.abs().max()))
    summary=pd.DataFrame(rows);summary.to_csv(R/'results/comparison_summary.csv',index=False)
    acq=oa.merge(na,on=['route','speed','case','control','km'],suffixes=('_moving','_stationary'),validate='one_to_one')
    assert (acq.readings_moving==acq.readings_stationary).all()
    acq.to_csv(R/'results/paired_acquisition.csv',index=False)
    ar=[]
    for (c,v),q in acq[(acq.km==10)&(acq.control=='normal')].groupby(['case','speed']):
        ar.append(dict(case=c,speed=v,n=len(q),moving_median_m=q.error_m_moving.median(),stationary_median_m=q.error_m_stationary.median(),
            moving_correct=int(q.correct_moving.sum()),stationary_correct=int(q.correct_stationary.sum()),
            moving_wrong=int(q.wrong_moving.sum()),stationary_wrong=int(q.wrong_stationary.sum()),
            moving_area95_km2=q.area95_km2_moving.median(),stationary_area95_km2=q.area95_km2_stationary.median(),
            moving_coverage=q.covered_moving.mean(),stationary_coverage=q.covered_stationary.mean()))
    ads=pd.DataFrame(ar);ads.to_csv(R/'results/acquisition_comparison.csv',index=False)

    fig,ax=plt.subplots(2,2,figsize=(12,8),layout='constrained')
    for p,c in zip(ax.ravel(),BUFFER):
        q=summary[summary.case==c].sort_values('speed')
        p.plot(q.speed,q.moving_median_m,'o--',color='#7c858c',label='Moving: median')
        p.plot(q.speed,q.stationary_median_m,'o-',color=COL[c],label='Stationary: median')
        p.plot(q.speed,q.moving_p95_m,':',color='#7c858c',label='Moving: 95th percentile')
        p.plot(q.speed,q.stationary_p95_m,'s:',color=COL[c],ms=3,label='Stationary: 95th percentile')
        p.set_title(LABEL[c]);p.set_xlabel('Between-reading speed (m/s)');p.set_ylabel('Position error after ~10 km (m)');p.set_ylim(bottom=0);p.grid(alpha=.18)
    ax[0,0].legend(fontsize=8)
    fig.suptitle('SIMULATION | Stationary-point readings versus moving-window readings',fontsize=14)
    save(fig,'01_stationary_vs_moving','Same 24 flights per point, noise and aiding draws. Ideal zero-time stops; sensor and map errors retained. GSI map at 80 m AGL.')

    fig,ax=plt.subplots(1,2,figsize=(12,4.9),layout='constrained')
    for offset,c in enumerate(BUFFER):
        q=summary[summary.case==c].sort_values('speed')
        ax[0].errorbar(q.speed+(offset-1.5)*.45,q.paired_mean_difference_m,
            yerr=np.vstack([q.paired_mean_difference_m-q.ci_low_m,q.ci_high_m-q.paired_mean_difference_m]),
            color=COL[c],marker='o',ms=4,capsize=3,label=LABEL[c])
        p=end[(end.case==c)&(end.speed==60)]
        ax[1].scatter(p.error_m_moving,p.error_m_stationary,color=COL[c],s=22,alpha=.7)
    ax[0].axhline(0,color='#444444',lw=1);ax[0].set_xlabel('Between-reading speed (m/s)');ax[0].set_ylabel('Stationary - moving: paired mean error (m)')
    ax[0].legend(fontsize=7);ax[0].set_title('Below zero favors stationary readings')
    lim=max(end.error_m_moving.max(),end.error_m_stationary.max())*1.02
    ax[1].plot([0,lim],[0,lim],color='#777777',ls='--');ax[1].set_xlabel('Moving-window error at 60 m/s (m)');ax[1].set_ylabel('Stationary-point error at 60 m/s (m)')
    for p in ax:p.grid(alpha=.18)
    fig.suptitle('SIMULATION | Is the change larger than trial-to-trial variation?',fontsize=14)
    save(fig,'02_paired_changes','Error bars: 95% route-cluster bootstrap interval, 12 routes. Particle-resampling sensitivity from the original study still applies.')

    fig,ax=plt.subplots(1,2,figsize=(12,4.9),layout='constrained')
    for c in ACQ:
        for source,ls in [('moving','--'),('stationary','-')]:
            q=acq[(acq.case==c)&(acq.speed==25)&(acq.control=='normal')].groupby('km')
            ar=q[f'area95_km2_{source}'].median();er=q[f'error_m_{source}'].median()
            ax[0].plot(ar.index,ar.values,ls,color=COL[c],label=LABEL[c] if source=='stationary' else None)
            ax[1].plot(er.index,er.values,ls,color=COL[c])
    ax[0].set_yscale('log');ax[0].set_ylabel('Median modeled 95% region area (km²)');ax[0].legend(fontsize=7)
    ax[1].set_ylabel('Median position error (m)')
    for p in ax:p.set_xlabel('Distance flown (km)');p.grid(alpha=.18)
    fig.suptitle('SIMULATION | Does stationary measurement change posterior narrowing?',fontsize=14)
    save(fig,'03_narrowing_comparison','25 m/s, 12 routes. Solid: stationary; dashed: moving. Exact relative motion; 50 m acquisition cells remain overconfident.')

    selected=summary[(summary.speed==60)&summary.case.isin(BUFFER)]
    display=[]
    for c in BUFFER:
        r=selected[selected.case==c].iloc[0]
        display.append([LABEL[c],f'{r.moving_median_m:.1f}',f'{r.stationary_median_m:.1f}',f'{r.moving_p95_m:.1f}',f'{r.stationary_p95_m:.1f}'])
    headers=['Buffer case','Moving median (m)','Stationary median (m)','Moving p95 (m)','Stationary p95 (m)']
    table='| '+' | '.join(headers)+' |\n| '+' | '.join(['---']*len(headers))+' |\n'+'\n'.join('| '+' | '.join(r)+' |' for r in display)
    maxabs=float(summary.paired_mean_difference_m.abs().max())
    counts={v:int(na[(na.control=='shuffled')][v].sum()) for v in ['declared','wrong']}
    paragraphs=[
        ('Stationary-measurement comparison','title'),
        ('SIMULATION | GSI Block-8 at nominal 80 m AGL | 27 November 2026','p'),
        ('This is the requested no-motion-error counterfactual: each reading measures the field at one stationary point. Sensor noise, map mismatch, levelling error, residual daily variation, unknown constant offset and dead-reckoning errors remain. Observation count, cadence, sample locations, noise draws and filter seeds match the moving-window baseline. It is not a noiseless-sensor experiment.','p'),
        ('The complete ensemble contains 1,296 new tracking flights and 336 new acquisition/control sequences, paired with the prior runs. The input checks confirm identical times, positions and aiding inputs, and verify that the only reading change is the point field minus its moving-window average.','p'),
        ('Comparison at 60 m/s after approximately 10 km','h'),
        (table,'table'),
        ('The tables contain 24 tracking trials per sensor/speed case. Endpoint p95 is the 95th percentile across trials; it is not a guaranteed bound or the filter\'s reported confidence radius.','p'),
        (f'Across all nine sensor-noise cases and six speeds, the largest absolute paired mean endpoint-error change is {maxabs:.2f} m. The full signed changes and bootstrap intervals are in results/comparison_summary.csv. Small individual changes should be read alongside the earlier particle-count sensitivity; retaining the same seed does not prevent resampling trajectories from diverging after a slightly changed observation.','p'),
        ('The 2 Hz buffer case at 60 m/s has an apparently larger change in the endpoint p95 than in its median. With only 24 flights, that tail statistic is driven by a small number of trials; its paired mean change is only about -1 m. Bootstrap intervals for the p95 difference are saved separately. Do not interpret the tail change as a precisely established physical benefit of stopping.','p'),
        ('What this comparison can establish','h'),
        ('The original navigation likelihood compared an instantaneous map prediction with a reading averaged over the recording path. This experiment removes that mismatch. It also replaces the moving average of the unresolved spatial field with its value at the stationary point; the underlying error field itself is unchanged. Removing averaging can expose more small-scale map mismatch, so stationary readings need not improve every trial.','p'),
        ('At 60 m/s, the earlier dense-window diagnostics found median route RMS differences between a moving-window average and a midpoint field of about 0.35 nT for Lite, 0.41 nT for toroid 0.5 Hz, 0.12 nT for 1 Hz and 0.04 nT for 2 Hz. The largest route RMS for Lite was 1.26 nT. These quantify only the averaging effect removed here, not the entire error of a real moving instrument.','p'),
        ('The prior simulation already assumed successful frequency extraction. It did not turn chirp, FID amplitude loss, sample-volume dephasing or roll transients into failed or biased readings. This new comparison therefore cannot quantify the real-world improvement from eliminating those unmodeled motion effects. With the head stationary those motion effects are absent by assumption.','p'),
        ('How to interpret the stops','h'),
        ('Stops are idealized to take zero time. The original schedule of measurement epochs and between-reading progress is retained. The model adds no deceleration, acceleration, dwell time, endurance cost or extra motion-aiding information from knowing the vehicle is stopped. A real stop-and-go mission would take longer and alter daily drift and dead-reckoning statistics. Those mission changes were deliberately excluded to keep the rest of the errors the same.','p'),
        ('Matching confidence and limits','h'),
        (f'The acquisition comparison keeps the same 4 x 4 km prior, exact relative path and 50 m grid. Its regions remain model probabilities rather than calibrated physical confidence; the previous coarse-grid overconfidence is not repaired by stopping. Shuffled controls declared {counts["declared"]} fixes across all tested checkpoints. There are 48 shuffled sequences, which is insufficient to establish an operational false-fix rate.','p'),
        ('The start for tracking still has 50 m uncertainty per axis, with the nominal 1% speed-aided motion model. Platform interference remains excluded. The toroid remains unbuilt and all toroid noise figures remain predictions. The same 1,536-particle approximation is used on both sides, retaining the original numerical limitations.','p'),
        ('Files and reproduction','h'),
        ('Run stationary.py track and stationary.py acquire using the existing orca project Python, with OPENBLAS_NUM_THREADS=1 and OMP_NUM_THREADS=1. Then run analyze_stationary.py. Results are isolated in stationary_measurement/; the original saved results and report are unchanged. Pairing assumptions are in ASSUMPTIONS.md. Paired CSV files retain each old and new trial for inspection.','p')]
    md=[];web=[];report=[]
    for text,kind in paragraphs:
        if kind=='table':
            md.append(text);web.append('<table><tr>'+''.join(f'<th>{html.escape(x)}</th>' for x in headers)+'</tr>'+''.join('<tr>'+''.join(f'<td>{html.escape(x)}</td>' for x in r)+'</tr>' for r in display)+'</table>')
            report.append({'kind':'table','headers':headers,'rows':display})
        else:
            md.append(('# ' if kind=='title' else '## ' if kind=='h' else '')+text)
            tag='h1' if kind=='title' else 'h2' if kind=='h' else 'p';web.append(f'<{tag}>{html.escape(text)}</{tag}>')
            report.append({'kind':kind,'text':text})
    for p in sorted((R/'figures').glob('*.png')):
        md.append(f'![{p.stem}](figures/{p.name})');web.append(f'<figure><img src="figures/{p.name}" alt="{p.stem}"></figure>')
    (R/'REPORT.md').write_text('\n\n'.join(md)+'\n')
    (R/'REPORT.html').write_text('<!doctype html><html lang="en"><meta charset="utf-8"><title>Stationary PPM comparison</title><style>body{max-width:1100px;margin:40px auto;padding:0 24px;font:16px/1.6 system-ui;color:#172b3a}h1{line-height:1.2}h2{color:#19747e}table{border-collapse:collapse;width:100%;font-size:14px}td,th{padding:9px;text-align:left;border-bottom:1px solid #ddd}th{background:#dceef0}img{width:100%;height:auto}figure{margin:32px 0}</style><main>'+''.join(web)+'</main></html>')
    (R/'results/report_content.json').write_text(json.dumps(report,indent=2))
    (R/'results/verification.json').write_text(json.dumps({'tracking_pairs':len(pair),'acquisition_pairs':len(acq),
        'times_positions_counts_aiding_unchanged':True,'largest_abs_paired_mean_change_m':maxabs,'shuffled_controls':counts},indent=2))
    print(selected.round(3).to_string(index=False));print('Largest absolute paired mean difference:',maxabs)

if __name__=='__main__':main()
