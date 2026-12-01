"""Quiet test-flight summaries; field-independent selection and calibration sensitivity."""
from pathlib import Path
import json
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from analyze import apply,ROOT,OUT


def main():
    models=json.loads((OUT/'models.json').read_text());w=np.array(models['ellipsoid']['parameters'])
    folds=[np.array(f['parameters']) for f in json.loads((OUT/'fold_parameters.json').read_text()) if f['model']=='ellipsoid']
    rows=[];selection=[]
    for n,interval in [(37,(20,330)),(39,(5,33))]:
        d=pd.read_csv(OUT/f'flight_{n}_disjoint_pairs.csv');raw=pd.read_csv(ROOT/'input'/f'flight_{n:04}'/'mav/DISTANCE_SENSOR.csv')
        md=json.loads((ROOT/'input'/f'flight_{n:04}'/'mag_aligned.json').read_text());t0=float(d.t_mono.iloc[0]-d.t.iloc[0])
        raw['t']=raw.t_mono-t0-md['delivery_delay_s'];raw['valid']=raw.current_distance.between(raw.min_distance,raw.max_distance)&(raw.orientation==25)
        for start in np.arange(*interval,2):
            if start+2>interval[1]:continue
            s=d[d.t.between(start,start+2,inclusive='left')].dropna(subset=['p','q','r','roll','pitch','yaw','ina_a'])
            h=raw[raw.t.between(start,start+2,inclusive='left')];hv=h.loc[h.valid,'current_distance']/100
            rate=np.degrees(np.sqrt(np.mean(np.sum(s[['p','q','r']].to_numpy()**2,axis=1))))
            rs,ps=np.degrees(s[['roll','pitch']].std());ys=np.degrees(np.std(np.unwrap(s.yaw.to_numpy())))
            accepted=len(s)>=65 and rate<=15 and rs<=1.5 and ps<=1.5 and ys<=2 and s.ina_a.std()<=.55 and h.valid.mean()>=.8 and hv.quantile(.9)-hv.quantile(.1)<=.08 and hv.median()>=.25 and s.armed.min()>.99
            record=dict(flight=n,start_s=start,end_s=start+2,accepted=accepted,rate_rms_deg_s=rate,roll_sd_deg=rs,pitch_sd_deg=ps,yaw_sd_deg=ys,current_sd_a=s.ina_a.std(),height_valid_fraction=h.valid.mean(),height_m=hv.median(),height_p10_m=hv.quantile(.1),height_p90_m=hv.quantile(.9))
            selection.append(record)
            if not accepted:continue
            v=s[['bx_ut','by_ut','bz_ut']].to_numpy();corrected=apply(v,w,'ellipsoid');means=[apply(v,p,'ellipsoid').mean() for p in folds]
            rows.append(dict(**record,samples=len(s),raw_mean_ut=s.btot_ut.mean(),raw_sd_ut=s.btot_ut.std(),corrected_mean_ut=corrected.mean(),corrected_sd_ut=corrected.std(ddof=1),calibration_sensitivity_min_ut=min(means),calibration_sensitivity_max_ut=max(means)))
    pd.DataFrame(selection).to_csv(OUT/'quiet_selection.csv',index=False)
    q=pd.DataFrame(rows);q.to_csv(OUT/'quiet_totals.csv',index=False)
    fig,axes=plt.subplots(2,1,figsize=(13,8),layout='constrained')
    for axis,n in zip(axes,[37,39]):
        subset=q[q.flight==n] if len(q) else q
        if subset.empty:
            axis.text(.5,.5,'No 2 s windows pass the fixed quiet/height criteria',ha='center',transform=axis.transAxes)
        else:
            t=(subset.start_s+subset.end_s)/2
            axis.errorbar(t,subset.corrected_mean_ut,yerr=subset.corrected_sd_ut,fmt='o',capsize=4,label='Ellipsoid-corrected mean ± within-window SD',color='#2a6692')
            for x,r in zip(t,subset.itertuples()):axis.plot([x,x],[min(r.calibration_sensitivity_min_ut,r.corrected_mean_ut),max(r.calibration_sensitivity_max_ut,r.corrected_mean_ut)],color='#c08030',lw=5,alpha=.55)
            axis.plot([],[],color='#c08030',lw=5,alpha=.55,label='Range from five blocked calibration fits (not a 95% CI)')
            axis.legend(fontsize=9)
        axis.set(xlabel='Session time (s)',ylabel='Candidate total (µT)',title=f'Flight {n}: quiet windows selected without magnetic readings');axis.grid(alpha=.2)
    fig.suptitle('Quiet-window totals and calibration sensitivity',fontsize=15)
    fig.supxlabel('Native disjoint pairs; unknown absolute gain, spatial gradients and model bias are not included in these bars.',fontsize=10)
    fig.savefig(OUT/'quiet_totals.png',dpi=155);plt.close(fig)
    text='Quiet-window method: 2 s disjoint windows; rate RMS <=15deg/s, roll/pitch SD<=1.5deg, yaw SD<=2deg, current SD<=0.55A; >=80% valid downward raw lidar; height P90-P10<=0.08m and median>=0.25m. No magnetic value used for selection. Blue error bars are empirical within-window variability, not standard errors. Gold ranges come from the five leave-block-out calibration fits, not independent replicate calibrations or confidence intervals. These bars do not establish absolute magnetic accuracy. No altitude-to-Z subtraction is made.'
    (OUT/'quiet_method.txt').write_text(text)
    print(q.round(4).to_string(index=False))

if __name__=='__main__':main()
