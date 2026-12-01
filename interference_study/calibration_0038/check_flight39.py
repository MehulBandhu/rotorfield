"""Detailed Flight39 audit with fixed Flight38 calibration; no refitting."""
import json,hashlib,base64
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.ticker import ScalarFormatter,MultipleLocator
from analyze import ROOT,OUT,apply


def main():
    dest=OUT/'flight39_check';dest.mkdir(exist_ok=True)
    d=pd.read_csv(OUT/'flight_39_disjoint_pairs.csv');models=json.loads((OUT/'models.json').read_text());w=np.array(models['ellipsoid']['parameters'])
    d['corrected_nt']=apply(d[['bx_ut','by_ut','bz_ut']].to_numpy(),w,'ellipsoid')*1000
    folds=[np.array(f['parameters']) for f in json.loads((OUT/'fold_parameters.json').read_text()) if f['model']=='ellipsoid']
    candidates=np.column_stack([apply(d[['bx_ut','by_ut','bz_ut']].to_numpy(),p,'ellipsoid')*1000 for p in folds])
    h=pd.read_csv(ROOT/'input/flight_0039/mav/DISTANCE_SENSOR.csv');md=json.loads((ROOT/'input/flight_0039/mag_aligned.json').read_text())
    h['t']=h.t_mono-d.t_mono.iloc[0]-md['delivery_delay_s'];h['valid']=h.current_distance.between(h.min_distance,h.max_distance)&(h.orientation==25)
    h['height_m']=np.where(h.valid,h.current_distance/100,np.nan)
    selection=[]
    for start in np.arange(1,38,.5):
        s=d[d.t.between(start,start+2,inclusive='left')].dropna(subset=['p','q','r','roll','pitch','yaw','ina_a']);hs=h[h.t.between(start,start+2,inclusive='left')];hv=hs.loc[hs.valid,'height_m']
        if len(s)<65:continue
        rate=np.degrees(np.sqrt(np.mean(np.sum(s[['p','q','r']].to_numpy()**2,axis=1))))
        rs,ps,ys=np.degrees(s[['roll','pitch','yaw']].std());isd=s.ina_a.std();span=hv.quantile(.9)-hv.quantile(.1)
        checks={'rate':rate<=15,'roll':rs<=1.5,'pitch':ps<=1.5,'yaw':ys<=2,'current':isd<=.55,'lidar_valid':hs.valid.mean()>=.8,'height_stable':span<=.08,'airborne_height':hv.median()>=.25,'armed':s.armed.min()>.99}
        selection.append(dict(start_s=start,end_s=start+2,quiet=all(checks.values()),failed_criteria=','.join(k for k,v in checks.items() if not v),rate_rms_deg_s=rate,roll_sd_deg=rs,pitch_sd_deg=ps,yaw_sd_deg=ys,current_sd_a=isd,height_m=hv.median(),height_span_m=span))
    sel=pd.DataFrame(selection);sel.to_csv(dest/'quiet_scan_half_second_step.csv',index=False)
    assert not sel.quiet.any()
    summaries=[]
    for start in range(0,45,5):
        mask=d.t.between(start,start+5,inclusive='left').to_numpy();s=d[mask]
        if len(s)==0:continue
        hs=h[h.t.between(start,start+5,inclusive='left')];hv=hs.loc[hs.valid,'height_m']
        summaries.append(dict(start_s=start,end_s=float(min(start+5,d.t.max())),samples=len(s),mean_nt=s.corrected_nt.mean(),sd_nt=s.corrected_nt.std(),min_nt=s.corrected_nt.min(),max_nt=s.corrected_nt.max(),height_m=hv.median(),height_p10_m=hv.quantile(.1),height_p90_m=hv.quantile(.9),current_a=s.ina_a.mean(),current_sd_a=s.ina_a.std(),calibration_subset_low_nt=float(candidates[mask].mean(0).min()),calibration_subset_high_nt=float(candidates[mask].mean(0).max())))
    tab=pd.DataFrame(summaries);tab.to_csv(dest/'five_second_summary.csv',index=False)
    plateau=d[d.t.between(5,10,inclusive='left')].copy();plateau.to_csv(dest/'descriptive_5_10s_samples.csv',index=False)
    air=d[d.t.between(5,33,inclusive='left')&(d.ina_a>12)&(d.armed>.99)].dropna(subset=['roll','pitch','yaw','ina_a','mag_temp_c'])
    corr=air[['corrected_nt','roll','pitch','yaw','ina_a','lidar_m','mag_temp_c','t']].corr()['corrected_nt'].to_dict()
    latest={}
    for f in ['mag_aligned.csv','meta.json']:
        original=ROOT/'input/flight_0039'/f;current=__import__('pathlib').Path.home()/'Downloads/flight_0039'/f
        same=hashlib.sha256(original.read_bytes()).digest()==hashlib.sha256(current.read_bytes()).digest();assert same;latest[f]=same
    audit={'flight':39,'calibration':'Flight38 ellipsoid, unchanged; no fitting to Flight39','latest_download_matches_snapshot':latest,
        'motion_quiet_intervals_found':int(sel.quiet.sum()),'search':'2s windows every0.5s, within39; same thresholds as37, samples>=65',
        'descriptive_plateau':'5–10s, a fixed5s summary bin observed to be magnetically flat; NOT selected independently of magnetic flatness and NOT motion-qualified',
        'correlations_airborne_descriptive_not_causal':corr,'plateau_summary':tab[tab.start_s==5].to_dict('records')[0],
        'limitations':['No independent reference; no absolute field claim','Temperature changes with time; no thermal cause proved','Props-off calibration does not identify loaded-current effects','Five calibration subsets measure sensitivity, not confidence coverage','No airborne2s window meets motion/height/current criteria; cannot label plateau a quiet hover']}
    (dest/'audit.json').write_text(json.dumps(audit,indent=2))
    fig,ax=plt.subplots(5,1,figsize=(13,11),sharex=True,layout='constrained')
    ax[0].fill_between(d.t,candidates.min(1)/1000,candidates.max(1)/1000,color='#bc883c',alpha=.18,label='Calibration-subset range (not CI)')
    ax[0].plot(d.t,d.corrected_nt/1000,color='#21618d',lw=.8,label='Corrected total');ax[0].set_ylabel('|B| (µT)');ax[0].legend(fontsize=9,ncol=2)
    ax[1].plot(h.t,h.height_m,color='#a37434',lw=.8);ax[1].set_ylabel('Valid lidar (m)')
    for col in ['roll','pitch','yaw']:
        angle=d[col]-(d[col].median() if col=='yaw' else 0);ax[2].plot(d.t,np.degrees(angle),label=col if col!='yaw' else 'relative yaw',lw=.7)
    ax[2].set_ylabel('Angles (deg)');ax[2].legend(ncol=3,fontsize=9)
    ax[3].plot(d.t,d.ina_a,color='#5b8056',lw=.7);ax[3].set_ylabel('Discharge (A)')
    ax[4].plot(d.t,d.mag_temp_c,color='#996e91',lw=.8);ax[4].set(ylabel='Chip temp (°C)',xlabel='Time from recording start (s)')
    for a in ax:a.axvspan(5,10,color='#82b8a2',alpha=.16);a.set_xlim(0,d.t.max());a.grid(alpha=.2)
    fig.suptitle('Flight 39 — corrected field aligned with height, motion, current and temperature',fontsize=15)
    fig.supxlabel('Green interval is magnetically flat in this record; it fails the independent motion-based quiet-hover test.',fontsize=10)
    fig.savefig(dest/'flight39_aligned_check.png',dpi=155);plt.close(fig)
    fig,ax=plt.subplots(1,2,figsize=(13,4.5),layout='constrained')
    b=plateau.corrected_nt.to_numpy();mean=b.mean();sd=b.std(ddof=1)
    ax[0].plot(plateau.t,b,'o-',ms=2.5,lw=.6,color='#21618d');ax[0].axhline(mean,color='#306544',ls='--');ax[0].axhspan(mean-sd,mean+sd,color='#7ca68b',alpha=.18)
    ax[0].set(xlabel='Recording time (s)',ylabel='Corrected magnitude (nT)',title=f'5–10s: mean {mean:,.1f} nT; SD {sd:.1f} nT')
    ax[1].hist(b,bins=np.arange(np.floor(b.min()/10)*10,np.ceil(b.max()/10)*10+10.1,10),color='#4b85a8',edgecolor='white');ax[1].axvline(mean,color='#306544',ls='--')
    ax[1].set(xlabel='Corrected magnitude (nT)',ylabel='Sample count',title=f'Empirical distribution, N={len(b)}; 10nT bins')
    for axis in [ax[0].yaxis,ax[1].xaxis]:
        fmt=ScalarFormatter(useOffset=False);fmt.set_scientific(False);axis.set_major_formatter(fmt);axis.set_major_locator(MultipleLocator(25))
    for a in ax:a.grid(alpha=.2)
    fig.supxlabel('Descriptive magnetic plateau, not a motion-qualified quiet hover. SD includes temporal change and is not absolute accuracy.',fontsize=10)
    fig.savefig(dest/'flight39_plateau_nt.png',dpi=170);plt.close(fig)
    assert np.isclose(mean,tab.loc[tab.start_s==5,'mean_nt'].iloc[0])
    def img(name):return '<img style="width:100%" alt="'+name+'" src="data:image/png;base64,'+base64.b64encode((dest/name).read_bytes()).decode()+'">'
    report='<html><meta charset="utf-8"><title>Flight39 detailed check</title><body style="font:17px/1.6 system-ui;max-width:1200px;margin:30px auto;padding:20px"><h1>Flight39 detailed check</h1><p>Fixed Flight38 calibration, no refitting. Native disjoint SET/RESET pairs; no additional smoothing on these plots. Corrected magnitude shows a descriptive plateau at5–10s, followed by much larger changes. No two-second window meets the same independent quiet-hover criteria used for Flight37, even on a0.5s search grid. The plateau is therefore descriptive, not a validated quiet-field estimate.</p>'+img('flight39_aligned_check.png')+img('flight39_plateau_nt.png')+tab.round(3).to_html(index=False)+'<pre style="white-space:pre-wrap">'+json.dumps(audit,indent=2)+'</pre></body></html>'
    (dest/'REPORT.html').write_text(report)
    print(tab.round(3).to_string(index=False));print(json.dumps(audit,indent=2))

if __name__=='__main__':main()
