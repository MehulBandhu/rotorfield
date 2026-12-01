"""Quiet-window selection independent of magnetics; conditional heading normalization."""
from pathlib import Path
import json,base64
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from yaw_regression import design,fit

ROOT=Path(__file__).resolve().parent;OUT=ROOT/'results/quiet';INTERVALS=[(80,132),(192,234)];REF=np.radians(-145.)
RNG=np.random.default_rng(3611)

def block_indices(n,length):
    length=min(length,n)
    starts=RNG.integers(0,n-length+1,size=int(np.ceil(n/length)))
    return np.concatenate([np.arange(s,s+length) for s in starts])[:n]

def main():
    OUT.mkdir(exist_ok=True)
    d=pd.read_csv(ROOT/'results/nonoverlapping_pairs.csv')
    a=pd.read_csv(ROOT/'input/flight_0036/mag_aligned.csv')
    r=pd.read_csv(ROOT/'input/flight_0036/mav/DISTANCE_SENSOR.csv')
    md=json.loads((ROOT/'input/flight_0036/mag_aligned.json').read_text())
    r['t']=r.t_mono-a.t_mono.iloc[0]-md['delivery_delay_s']
    r['valid']=r.current_distance.between(r.min_distance,r.max_distance)&(r.orientation==25)
    rows=[];windows=[]
    for k,start,end in [(0,32,40),(1,46,152),(2,166,260)]:
        for begin in np.arange(start,end,2):
            s=d[d.t.between(begin,begin+2,inclusive='left')].copy();h=r[r.t.between(begin,begin+2,inclusive='left')]
            hv=h.loc[h.valid,'current_distance']/100
            rate=float(np.degrees(np.sqrt(np.mean(np.sum(s[['p','q','r']].to_numpy()**2,axis=1)))))
            rs,ps,ys=np.degrees(s[['roll','pitch','yaw']].std())
            i_sd=s.ina_a.std();fraction=h.valid.mean();hspan=hv.quantile(.9)-hv.quantile(.1)
            checks=[len(s)>=65,rate<=15,rs<=1.5,ps<=1.5,ys<=2,i_sd<=.55,fraction>=.8,hspan<=.08,hv.median()>=.25]
            row=dict(run=k,start_s=begin,end_s=begin+2,selected=all(checks),rate_rms_deg_s=rate,roll_sd_deg=rs,pitch_sd_deg=ps,yaw_sd_deg=ys,current_sd_a=i_sd,
                     lidar_valid_fraction=fraction,height_m=hv.median(),height_p10_m=hv.quantile(.1),height_p90_m=hv.quantile(.9),samples=len(s))
            rows.append(row)
            if all(checks):windows.append((row,s))
    pd.DataFrame(rows).to_csv(OUT/'all_window_selection.csv',index=False)
    assert len(windows)>0
    fits=[];boots=[]
    for start,end in INTERVALS:
        train=d[d.t.between(start,end,inclusive='left')].dropna(subset=['yaw','btot_ut'])
        yaw=train.yaw.to_numpy();tot=train.btot_ut.to_numpy()
        coef,_=fit(yaw,tot[:,None]);fits.append(coef[:,0])
        # Bootstrap whole time blocks, maintaining jointly sampled yaw and magnetic values.
        by_length={}
        dt=float(np.median(np.diff(train.t)))
        for seconds in [2,4,8]:
            draws=[]
            for b in range(600):
                ix=block_indices(len(train),round(seconds/dt))
                beta,_=fit(yaw[ix],tot[ix,None]);draws.append(beta[:,0])
            by_length[seconds]=np.array(draws)
        boots.append(by_length)
    result=[];exports=[]
    ref=design(np.array([REF]))[0]
    for row,s in windows:
        other=2-row['run'];yaw=s.yaw.to_numpy();delta=design(yaw)-ref
        raw=s.btot_ut.to_numpy();candidate=raw-delta@fits[other]
        local={**row,'yaw_mean_deg':float(np.degrees(s.yaw.mean())),'roll_mean_deg':float(np.degrees(s.roll.mean())),
               'pitch_mean_deg':float(np.degrees(s.pitch.mean())),'current_mean_a':float(s.ina_a.mean()),
               'z_mean_ut':float(s.bz_ut.mean()),'z_sd_ut':float(s.bz_ut.std()),
               'raw_mean_ut':float(raw.mean()),'raw_sd_ut':float(raw.std(ddof=1)),
               'heading_normalized_mean_ut':float(candidate.mean()),'heading_normalized_sd_ut':float(candidate.std(ddof=1)),
               'heading_correction_ut':float((delta@fits[other]).mean())}
        intervals=[]
        dt=float(np.median(np.diff(s.t)))
        for sec,betas in boots[other].items():
            samples=[]
            for beta in betas:
                # Local 0.5 s blocks retain temporal dependence; only four fit in this short window.
                ix=block_indices(len(s),round(.5/dt))
                samples.append(float(np.mean(raw[ix]-delta[ix]@beta)))
            lo,hi=np.quantile(samples,[.025,.975]);intervals.append((lo,hi))
            local[f'bootstrap_{sec}s_low_ut']=float(lo);local[f'bootstrap_{sec}s_high_ut']=float(hi)
        local['conditional_95_low_ut']=min(i[0] for i in intervals)
        local['conditional_95_high_ut']=max(i[1] for i in intervals)
        result.append(local)
        frame=s[['t','bx_ut','by_ut','bz_ut','btot_ut','yaw']].copy();frame['window_start_s']=row['start_s'];frame['heading_normalized_total_ut']=candidate;exports.append(frame)
    table=pd.DataFrame(result);table.to_csv(OUT/'quiet_field_totals.csv',index=False)
    pd.concat(exports).to_csv(OUT/'quiet_samples.csv',index=False)
    info={'scope':'Flight 36 only; all complete global-grid 2 s windows inside three armed cycles scanned; height validity rejects ground windows',
          'reference_yaw_deg':-145,'model':'total_magnitude = a + b cos(yaw) + c sin(yaw)',
          'normalization':'B_ref = measured |B| - [f_other_hover(yaw)-f_other_hover(reference_yaw)]',
          'correction_status':'conditional empirical heading normalization only; no altitude/Z subtraction or absolute calibration',
          'selection':'Fixed disjoint 2 s windows. >=65 samples, rate RMS <=15 deg/s, roll/pitch SD <=1.5 deg, yaw SD <=2 deg, current SD <=0.55 A, valid raw downward lidar fraction >=0.8, height P90-P10 <=0.08 m, median height >=0.25 m. No magnetic statistic used.',
          'lidar_validity':'Protocol min/max range and downward orientation checked; 180 m rejected. Valid in-range outliers may remain. Window medians/quantiles used; invalid returns never interpolated.',
          'uncertainty':'Approximate conditional 95% bootstrap range for window mean: train on other hover; moving blocks of 2,4,8 s, 600 draws each, local 0.5 s blocks; envelope of percentile intervals. Preserves serial structure approximately; only four local blocks fit in 2 s. Stationarity/exchangeability assumed; not a rigorous absolute accuracy interval.',
          'excluded_uncertainty':['unknown gain/offset/soft-iron errors','yaw estimator error','unmeasured horizontal displacement/field gradients','lidar absolute accuracy/boom geometry','model structural error and nonstationarity'],
          'altitude_z_conclusion':'Only four short, unequal-pose windows at approximately three heights. Sensor Z orientation relative to gravity unverified. Altitude and run/pose are confounded; no defensible altitude-to-Z correction is identified.',
          'coefficients_by_training_hover':np.array(fits).tolist(),'selected_windows':len(table),'total_selected_s':2*len(table)}
    (OUT/'method.json').write_text(json.dumps(info,indent=2))
    # Plot field estimates and time-resolved selected portions.
    fig,ax=plt.subplots(2,1,figsize=(12,8),layout='constrained',gridspec_kw={'height_ratios':[1,1]})
    pos=np.arange(len(table));raw=table.raw_mean_ut.to_numpy();norm=table.heading_normalized_mean_ut.to_numpy()
    ax[0].errorbar(pos-.07,raw,yerr=table.raw_sd_ut,fmt='o',capsize=5,color='#2c6692',label='Measured mean ± within-window SD')
    ax[0].errorbar(pos+.07,norm,yerr=np.vstack([norm-table.conditional_95_low_ut,table.conditional_95_high_ut-norm]),fmt='s',capsize=5,color='#bc742f',label='Heading-normalized mean: conditional 95% bootstrap range')
    labels=[f'{int(v.start_s)}–{int(v.end_s)} s\nh≈{v.height_m:.2f} m; run {int(v.run)}' for _,v in table.iterrows()]
    ax[0].set(xticks=pos,xticklabels=labels,ylabel='Total magnitude (µT)',title='Selected relatively quiet intervals: original and reference-heading estimates')
    ax[0].legend(fontsize=9);ax[0].grid(alpha=.2)
    for k,frame in enumerate(exports):
        ax[1].plot(frame.t-frame.t.iloc[0],frame.heading_normalized_total_ut-table.heading_normalized_mean_ut.iloc[k],label=f'{int(table.start_s.iloc[k])}–{int(table.end_s.iloc[k])} s',lw=.8)
    ax[1].set(xlabel='Time within quiet interval (s)',ylabel='Normalized field − window mean (µT)',title='Remaining variation within each interval; no smoothing')
    ax[1].legend(ncol=4);ax[1].grid(alpha=.2)
    fig.suptitle('Flight 36 — quiet-window field totals',fontsize=16)
    fig.supxlabel('Orange intervals exclude unknown calibration/model bias. These are not absolute geomagnetic-field accuracy bars.',fontsize=10)
    fig.savefig(OUT/'quiet_field_totals.png',dpi=160);plt.close(fig)
    fig,ax=plt.subplots(1,2,figsize=(12,5),layout='constrained')
    for i,v in table.iterrows():
        color=['#2c6692','#bc742f'][int(v.run)-1]
        ax[0].errorbar(v.height_m,v.z_mean_ut,xerr=[[v.height_m-v.height_p10_m],[v.height_p90_m-v.height_m]],yerr=v.z_sd_ut,fmt='o',capsize=4,color=color)
        ax[0].annotate(f'{int(v.start_s)}–{int(v.end_s)} s',(v.height_m,v.z_mean_ut),xytext=(7,7),textcoords='offset points',fontsize=9)
    ax[0].set(xlabel='Median valid lidar range (m); bars P10–P90',ylabel='Sensor Z mean (µT); bars ±1 SD',title='Z versus height: descriptive only, no gradient fit');ax[0].grid(alpha=.2)
    ax[1].plot(a.t,a.btot_ut,color='#2c6692',lw=.6)
    for v in table.itertuples():ax[1].axvspan(v.start_s,v.end_s,color='#c88b38',alpha=.6)
    ax[1].set(xlabel='Session time (s)',ylabel='Measured |B| (µT)',title='Selected intervals in full recording');ax[1].grid(alpha=.2)
    fig.savefig(OUT/'z_height_and_selection.png',dpi=160);plt.close(fig)
    # Identity at the reference heading, with the measured baseline retained.
    assert np.allclose((design(np.array([REF]))-ref)@fits[0],0)
    assert np.isfinite(table.heading_normalized_mean_ut).all()
    assert np.all(table.conditional_95_low_ut<=table.heading_normalized_mean_ut)
    assert np.all(table.conditional_95_high_ut>=table.heading_normalized_mean_ut)
    images=''.join('<img style="width:100%" src="data:image/png;base64,'+base64.b64encode((OUT/name).read_bytes()).decode()+'" alt="'+name+'">' for name in ['quiet_field_totals.png','z_height_and_selection.png'])
    columns=['start_s','end_s','height_m','z_mean_ut','z_sd_ut','raw_mean_ut','raw_sd_ut','heading_normalized_mean_ut','conditional_95_low_ut','conditional_95_high_ut']
    report='<html lang="en"><meta charset="utf-8"><title>Flight 36 quiet intervals</title><body style="font:17px/1.6 system-ui;max-width:1200px;margin:30px auto;padding:20px"><h1>Flight 36: relatively quiet field totals</h1><p>30 November 2026. Four 2 s windows pass the motion/current/lidar criteria. No magnetic statistic was used for selection. These windows remain in motion (7–13 degrees/s rate RMS); they are relatively quiet, not stationary calibration measurements.</p><p><strong>No absolute correction is validated.</strong> Orange results are empirical total-magnitude normalization to −145° yaw, learned on the other hover. Z is unchanged. The two means at 0.60–0.61 m still differ by about 1.06 µT after normalization; model bias and/or genuine field variation remain. Do not combine these as repeated observations of one uniform field.</p>'+images+table[columns].round(4).to_html(index=False)+'<h2>Method and limitations</h2><pre style="white-space:pre-wrap">'+json.dumps(info,indent=2)+'</pre><p>Altitude cannot supply a missing independent magnetic reference. Sensor Z orientation is unverified, horizontal displacement is unknown, and a real height gradient would be signal rather than necessarily interference. No height term is subtracted. Heights are medians of valid raw returns; horizontal bars show their P10–P90 spread, not lidar calibration error.</p><p>Blue vertical bars are within-window ±1 SD, not confidence intervals. Orange bars are approximate conditional 95% block-bootstrap ranges for the mean, with model fits and local sampling resampled. They assume a stationary resampling model; only four 0.5 s blocks fit in a window. Known trends in these short traces make confidence coverage uncertain. Unknown gain, mounting, local-field and model bias are excluded. Sampling dependence is why the independent-sample SD/sqrt(N) formula was not used: <a href="https://www.nist.gov/publications/calculation-uncertainty-mean-autocorrelated-measurements?pub_id=151800">NIST: uncertainty of autocorrelated measurements</a>.</p><p>Reproduce with the project Python environment and quiet_analysis.py. Selection diagnostics, native selected samples, table and methodology JSON are saved alongside this report.</p></body></html>'
    (OUT/'REPORT.html').write_text(report)
    print(table.to_string(index=False));print(json.dumps(info,indent=2))

if __name__=='__main__':main()
