"""Sensitivity experiments for the single Flight 35 analysis."""
import json
from pathlib import Path
import numpy as np
import pandas as pd
from scipy import signal
from scipy.spatial.transform import Rotation
from analyze import HERE, FS, FEATURES, MODELS, prepare_grid, bandpass, fit, rms


def evaluate(t, x, y, name, cols, **labels):
    rows=[]
    hover=(t>=20)&(t<80)
    for k in range(5):
        a,b=20+k*12,32+k*12
        te=(t>=a)&(t<b);tr=hover&((t<a-8)|(t>=b+8))
        intercept,coef,cond=fit(x[tr][:,cols],y[tr])
        rows.append(dict(fold=k,model=name,rms_xy_nt=rms(y[te]-intercept-x[te][:,cols]@coef),**labels))
    return rows


def main(source):
    out=HERE/'results';d=pd.read_csv(source/'mag_aligned.csv');t,g=prepare_grid(d)
    y=g[['bx_ut','by_ut']].to_numpy()*1000;x=g[FEATURES].to_numpy()
    hover=(t>=20)&(t<80)
    rows=[]
    for band in [(.3,3),(3,10),(10,30)]:
        xf,yf=bandpass(x,band),bandpass(y,band)
        for name,cols in MODELS.items():rows+=evaluate(t,xf,yf,name,cols,band=f'{band[0]}-{band[1]} Hz')
    pd.DataFrame(rows).to_csv(out/'frequency_sensitivity.csv',index=False)
    xf,yf=bandpass(x),bandpass(y)
    rows=[]
    for lag in [-.04,-.02,0,.02,.04]:
        shifted=xf.copy()
        for j in range(4):shifted[:,j]=np.interp(t+lag,t,xf[:,j])
        for name in ['attitude','attitude_current_pwm']:
            rows+=evaluate(t,shifted,yf,name,MODELS[name],attitude_advance_ms=lag*1000)
    pd.DataFrame(rows).to_csv(out/'timing_sensitivity.csv',index=False)
    raw=pd.read_csv(source/'ina260.csv')
    md=json.loads((source/'mag_aligned.json').read_text())
    reconstructed=np.interp(t+d.t_mono.iloc[0],raw.t_mono-md['ina260']['current_mid_before_ready_s'],-raw.current_a)
    changed=x.copy();changed[:,4]=reconstructed
    rows=evaluate(t,bandpass(changed),yf,'attitude_current_pwm_rebuilt_current',MODELS['attitude_current_pwm'])
    pd.DataFrame(rows).to_csv(out/'ina_timestamp_sensitivity.csv',index=False)
    gap_mask=np.zeros(len(t),dtype=bool)
    for name,clock,divisor in [('ATTITUDE','time_boot_ms',1000),('SERVO_OUTPUT_RAW','time_usec',1e6)]:
        msg=pd.read_csv(source/'mav'/f'{name}.csv')
        bad=np.flatnonzero(np.diff(msg[clock])/divisor>.03)
        for i in bad:
            a=msg.t_mono.iloc[i]-d.t_mono.iloc[0]-.2
            b=msg.t_mono.iloc[i+1]-d.t_mono.iloc[0]+.2
            gap_mask|=(t>=a)&(t<=b)
    rows=[]
    for k in range(5):
        a,b=20+k*12,32+k*12
        te=(t>=a)&(t<b)&~gap_mask;tr=hover&((t<a-8)|(t>=b+8))&~gap_mask
        for name,cols in MODELS.items():
            intercept,coef,_=fit(xf[tr][:,cols],yf[tr])
            error=yf[te]-intercept-xf[te][:,cols]@coef
            rows.append({'fold':k,'model':name,'test_samples':int(te.sum()),'rms_xy_nt':rms(error)})
    pd.DataFrame(rows).to_csv(out/'gap_sensitivity.csv',index=False)
    summary={}
    summary['gap_mask_fraction_hover']=float(gap_mask[hover].mean())
    for label,a,b in [('ground_early',1,3),('ground_ramp',4,11),('ground_after',95,118),('hover',20,80)]:
        s=d[d.t.between(a,b)]
        summary[label]={'start_s':a,'end_s':b,'current_min_a':float(s.ina_a.min()),'current_max_a':float(s.ina_a.max()),
                        'bxy_mean_ut':float(s.bxy_ut.mean()),'bxy_std_nt':float(s.bxy_ut.std()*1000),
                        'bx_first_difference_mad_scaled_nt':float(np.median(abs(np.diff(s.bx_ut)-np.median(np.diff(s.bx_ut))))/.67448975/np.sqrt(2)*1000),
                        'by_first_difference_mad_scaled_nt':float(np.median(abs(np.diff(s.by_ut)-np.median(np.diff(s.by_ut))))/.67448975/np.sqrt(2)*1000)}
    # A rigid, body-aligned coil model is a hypothesis, not an orientation calibration.
    rot=Rotation.from_euler('ZYX',g[['yaw','pitch','roll']].to_numpy()).as_matrix()
    projections=np.stack([rot[:,:,0],rot[:,:,1]],axis=1)
    pf=bandpass(projections)
    earth,_,_,_=np.linalg.lstsq(pf[hover].reshape(-1,3),yf[hover].reshape(-1),rcond=None)
    residual=yf[hover]-pf[hover]@earth
    summary['rigid_orientation_hypothesis']={'fitted_ned_ut':(earth/1000).tolist(),
        'magnitude_ut':float(np.linalg.norm(earth)/1000),'inclination_deg':float(np.degrees(np.arctan2(earth[2],np.hypot(earth[0],earth[1])))),
        'in_sample_band_rms_xy_nt':rms(residual),'design_condition':float(np.linalg.cond(pf[hover].reshape(-1,3))),
        'interpretation':'conditional fit only; 180-degree board reversal negates the fitted ambient vector and has identical residual, so orientation sign is unidentifiable without external information'}
    physical_rows=[]
    physical_coef=[]
    physical_oof={name:np.full_like(yf,np.nan) for name in ['rigid','rigid_current','rigid_current_pwm']}
    for k in range(5):
        a,b=20+k*12,32+k*12
        te=(t>=a)&(t<b);tr=hover&((t<a-8)|(t>=b+8))
        for name,ec in [('rigid',[]),('rigid_current',[4]),('rigid_current_pwm',[4,5,6,7])]:
            design=np.zeros((len(t),2,3+2*len(ec)))
            design[:,:,:3]=pf
            for j,c in enumerate(ec):
                design[:,0,3+2*j]=xf[:,c]
                design[:,1,4+2*j]=xf[:,c]
            # Joint field vector, separate electrical couplings on each measured coil.
            xt=design[tr].reshape(-1,design.shape[-1]);yt=yf[tr].reshape(-1)
            scale=np.sqrt(np.mean(xt*xt,axis=0))
            beta,_,rank,singular=np.linalg.lstsq(xt/scale,yt,rcond=None)
            assert rank==xt.shape[1]
            beta=beta/scale
            error=yf[te]-(design[te]@beta)
            physical_oof[name][te]=error
            physical_rows.append({'fold':k,'model':name,'rms_xy_nt':rms(error)})
            physical_coef.append({'fold':k,'model':name,'ned_ut':(beta[:3]/1000).tolist(),
                                  'electrical_nt_per_unit':beta[3:].tolist()})
    pd.DataFrame(physical_rows).to_csv(out/'physical_model_cv.csv',index=False)
    residual_export=pd.DataFrame({'t':t[hover]})
    for name,values in physical_oof.items():
        for j,axis in enumerate('xy'):residual_export[f'b{axis}_{name}_oof_diagnostic_nt']=values[hover,j]
    residual_export.to_csv(out/'physical_oof_diagnostics_100hz.csv',index=False)
    summary['physical_model_fold_coefficients']=physical_coef
    # Ground ramp slope with a linear time nuisance: inspect confounding, do not export a DC correction.
    ground=d[d.t.between(4,11)].iloc[::20]
    for axis in ['bx_ut','by_ut','bxy_ut']:
        _,coef,cond=fit(ground[['ina_a','t']].to_numpy(),ground[[axis]].to_numpy()*1000)
        summary.setdefault('ground_ramp_slopes',{})[axis]={'nt_per_a_conditional_on_time':float(coef[0,0]),'condition':cond}
    summary['hover_current_mean_a']=float(g.ina_a[hover].mean())
    summary['hover_current_std_a']=float(g.ina_a[hover].std())
    (out/'diagnostics.json').write_text(json.dumps(summary,indent=2))
    for filename in ['frequency_sensitivity.csv','timing_sensitivity.csv','ina_timestamp_sensitivity.csv']:
        frame=pd.read_csv(out/filename)
        keys=[c for c in frame.columns if c not in ['fold','rms_xy_nt']]
        aggregate=frame.groupby(keys).rms_xy_nt.apply(lambda v:np.sqrt(np.mean(v*v)))
        print(filename,aggregate.to_string())
    print(json.dumps(summary,indent=2))


if __name__=='__main__':
    import argparse
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--source',type=Path,default=Path.home()/'Downloads/flight_0035')
    main(parser.parse_args().source)
