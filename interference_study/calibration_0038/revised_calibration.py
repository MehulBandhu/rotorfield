"""Revised static calibration: clean window, fixed gain convention, untouched test flights."""
from pathlib import Path
import json,hashlib,base64
import numpy as np
import pandas as pd
from scipy.optimize import least_squares
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.ticker import ScalarFormatter
from analyze import ROOT,OUT,sphere,transform,apply

DEST=OUT/'revised_calibration';RNG=np.random.default_rng(38124)


def solve(v):
    sp,_=sphere(v);initial=np.r_[sp[:3],0.,0.,0.,0.,0.,np.log(sp[3])]
    result=least_squares(lambda w:np.linalg.norm((v-w[:3])@transform(w).T,axis=1)-np.exp(w[8]),initial,x_scale='jac',max_nfev=1500)
    w=result.x;l=transform(w);sv=np.linalg.svd(l,compute_uv=False)
    j=result.jac;norm=np.linalg.norm(j,axis=0);js=j/np.maximum(norm,1e-15)
    rank=np.linalg.matrix_rank(js,tol=1e-8);condition=float(np.linalg.cond(js))
    # A broad plausibility check rejects collapsed/unbounded shape fits; it does not set the field magnitude.
    valid=bool(result.success and np.isfinite(w).all() and rank==9 and sv.min()>.5 and sv.max()<2)
    status=dict(accepted=valid,optimizer_success=bool(result.success),nfev=result.nfev,scaled_jacobian_rank=int(rank),scaled_jacobian_condition=condition,matrix_singular_values=sv.tolist(),radius_ut=float(np.exp(w[8])))
    return w,status


def main():
    DEST.mkdir(exist_ok=True)
    data={n:pd.read_csv(OUT/f'flight_{n}_disjoint_pairs.csv') for n in [37,38,39]}
    d=data[38];t=d.t.to_numpy();v=d[['bx_ut','by_ut','bz_ut']].to_numpy()
    rate=np.degrees(np.sqrt(d.p*d.p+d.q*d.q+d.r*d.r)).to_numpy()
    cal=(t>=2)&(t<124.5)&(rate<60)
    w,status=solve(v[cal]);assert status['accepted']
    l=transform(w);radius=np.exp(w[8]);cal_values=apply(v[cal],w,'ellipsoid');sp,_=sphere(v[cal])
    calidx=np.flatnonzero(cal);assert np.min(np.diff(calidx))>=1 # All input rows are already globally disjoint raw pairs.
    # Unfiltered data require no filter guards; 2s temporal guards reduce local dependence.
    folds=[]
    edges=np.linspace(2,124.5,6)
    for k,(a,b) in enumerate(zip(edges[:-1],edges[1:])):
        te=cal&(t>=a)&(t<b);tr=cal&((t<a-2)|(t>=b+2));folds.append((f'blocked_{k+1}',tr,te))
    even=(t//10).astype(int)%2==0
    for name,tr0,te in [('even10_to_odd10',cal&even,cal&~even),('odd10_to_even10',cal&~even,cal&even)]:
        # Drop training samples within 1s of every 10s boundary.
        tr=tr0&((t%10)>1)&((t%10)<9);folds.append((name,tr,te))
    folds.extend([('turns_only_to_tilts',cal&(t<66),cal&(t>=66)),('tilts_only_to_turns',cal&(t>=66),cal&(t<66))])
    validation=[];fold_params=[]
    for name,tr,te in folds:
        try:
            fw,st=solve(v[tr]);row={'test':name,'train_samples':int(tr.sum()),'test_samples':int(te.sum()),**st}
            if st['accepted']:
                vals=apply(v[te],fw,'ellipsoid');err=vals-np.exp(fw[8]);row.update(heldout_mean_ut=float(vals.mean()),heldout_std_nt=float(vals.std()*1000),heldout_bias_nt=float(err.mean()*1000),heldout_rmse_nt=float(np.sqrt(np.mean(err**2))*1000))
                if name.startswith('blocked_'):fold_params.append(fw)
            validation.append(row)
        except (AssertionError,ValueError,RuntimeError,np.linalg.LinAlgError) as e:
            validation.append(dict(test=name,accepted=False,error=str(e)))
    pd.DataFrame(validation).to_csv(DEST/'validation.csv',index=False)
    # Moving-block calibration bootstrap: joint vector observations, retaining local serial dependence.
    boots=[];boot_status=[];vc=v[cal];tc=t[cal];dt=float(np.median(np.diff(tc)))
    for seconds in [6,12]:
        length=int(round(seconds/dt))
        for k in range(150):
            starts=RNG.integers(0,len(vc)-length+1,size=int(np.ceil(len(vc)/length)))
            ix=np.concatenate([np.arange(a,a+length) for a in starts])[:len(vc)]
            try:
                bw,bs=solve(vc[ix]);boot_status.append(dict(block_s=seconds,draw=k,**bs))
                if bs['accepted']:boots.append((seconds,bw))
            except (AssertionError,ValueError,RuntimeError,np.linalg.LinAlgError) as e:
                boot_status.append(dict(block_s=seconds,draw=k,accepted=False,error=str(e)))
    pd.DataFrame(boot_status).to_csv(DEST/'bootstrap_status.csv',index=False)
    np.savez(DEST/'bootstrap_parameters.npz',block_seconds=np.array([s for s,p in boots]),parameters=np.array([p for s,p in boots]))
    model={'offset_ut':w[:3].tolist(),'matrix':l.tolist(),'radius_ut':float(radius),'parameters':w.tolist(),'scale_convention':'det(matrix)=1; nominal raw overall gain retained; not absolute calibration','calibration':'Flight38 only, 2<=t<124.5, 3D gyro magnitude<60deg/s, globally disjoint SET/RESET pairs, no added filtering','fit_status':status,'calibration_samples':int(cal.sum()),'calibration_scatter_nt':float(cal_values.std()*1000),'bootstrap_attempted':len(boot_status),'bootstrap_accepted':len(boots),'model_type':'Static ellipsoid calibration, not a dynamic Tolles-Lawson fit'}
    (DEST/'model.json').write_text(json.dumps(model,indent=2))
    curves={};metrics=[]
    for n,df in data.items():
        vv=df[['bx_ut','by_ut','bz_ut']].to_numpy();df=df.copy();df['corrected_total_nt']=apply(vv,w,'ellipsoid')*1000;df['sphere_total_nt']=apply(vv,sp,'sphere')*1000
        df.to_csv(DEST/f'flight_{n}_corrected_native.csv',index=False);curves[n]=df
        if n==38:mask=cal
        elif n==37:mask=(df.t>=20)&(df.t<330)&(df.ina_a>12)&(df.armed>.99)
        else:mask=(df.t>=5)&(df.t<33)&(df.ina_a>12)&(df.armed>.99)
        for name,values in [('raw',df.btot_ut.to_numpy()*1000),('sphere',df.sphere_total_nt.to_numpy()),('ellipsoid',df.corrected_total_nt.to_numpy())]:
            vals=values[mask];metrics.append(dict(flight=n,phase='in_sample_calibration' if n==38 else 'heldout_airborne',model=name,n=int(np.sum(mask)),mean_nt=float(vals.mean()),std_nt=float(vals.std()),p05_nt=float(np.quantile(vals,.05)),p95_nt=float(np.quantile(vals,.95))))
    met=pd.DataFrame(metrics);met.to_csv(DEST/'flight_metrics.csv',index=False)
    quiet=pd.read_csv(OUT/'quiet_totals.csv');quiet=quiet[quiet.flight==37];qs=[]
    def summarize_sample(s):
        vv=s[['bx_ut','by_ut','bz_ut']].to_numpy();x=apply(vv,w,'ellipsoid')*1000;limits=[];by_block={}
        for seconds in [6,12]:
            estimates=np.array([apply(vv,p,'ellipsoid').mean()*1000 for bs,p in boots if bs==seconds])
            if len(estimates):
                ci=np.quantile(estimates,[.025,.975]);limits.append(ci);by_block[str(seconds)]=ci.tolist()
        sensitivity=[float(apply(vv,p,'ellipsoid').mean()*1000) for p in fold_params]
        return dict(n=len(s),mean_nt=float(x.mean()),sd_nt=float(x.std(ddof=1)),conditional_model_low_nt=float(min(ci[0] for ci in limits)),conditional_model_high_nt=float(max(ci[1] for ci in limits)),bootstrap_ranges_by_block_s=by_block,blocked_calibration_sensitivity_min_nt=min(sensitivity),blocked_calibration_sensitivity_max_nt=max(sensitivity))
    highmask=np.zeros(len(curves[37]),bool)
    for row in quiet.itertuples():
        mask=curves[37].t.between(row.start_s,row.end_s,inclusive='left').to_numpy();summary=summarize_sample(curves[37][mask]);summary.update(start_s=row.start_s,end_s=row.end_s,height_m=row.height_m)
        qs.append(summary)
        if row.height_m>=3.4:highmask|=mask
    q=pd.DataFrame(qs);q.to_csv(DEST/'flight37_quiet_totals.csv',index=False)
    high=summarize_sample(curves[37][highmask]);high['intervals_s']=[[88,90],[94,96],[96,98]];high['height_m']='3.41–3.42'
    f39=summarize_sample(curves[39][curves[39].t.between(5,10,inclusive='left')]);f39['status']='Descriptive magnetic plateau only; fails independent motion-quiet criteria';f39['interval_s']=[5,10]
    summary={'high_hover_flight37':high,'plateau_flight39':f39,'absolute_accuracy_verified':False,'selection':'Quiet portions carried forward from motion/current/height criteria; no reselection on corrected magnetics','uncertainty':'Conditional model-only 95% percentile envelope from 6s and12s calibration block bootstraps. Excludes unknown absolute gain, field gradients, systematic model error, and local-window sampling uncertainty. SD is observed within-window variation, not SEM. Calibration-stationarity assumptions may fail. Do not call these total accuracy intervals.','configuration':'User confirmed fixed hardware and near-stationary props-off rotations. Vertical/horizontal handling and field gradients remain possible.','source_hashes':{f'flight_{n}/{f}':hashlib.sha256((ROOT/'input'/f'flight_{n:04}'/f).read_bytes()).hexdigest() for n in [37,38,39] for f in ['mag_aligned.csv','mmc5983.csv','meta.json']}}
    (DEST/'summary.json').write_text(json.dumps(summary,indent=2))
    fig,axes=plt.subplots(3,1,figsize=(13,10),layout='constrained')
    f=curves[37]
    axes[0].plot(f.t,f.btot_ut,color='#89939c',lw=.6,label='Measured');axes[0].plot(f.t,f.corrected_total_nt/1000,color='#236b99',lw=.8,label='Revised Flight38 calibration');axes[0].set(ylabel='Magnitude (µT)',title='Flight37 — full recording');axes[0].legend(ncol=2)
    m=(f.t>=20)&(f.t<330)&(f.ina_a>12)&(f.armed>.99)
    axes[1].plot(f.t,np.where(m,f.corrected_total_nt,np.nan),color='#236b99',lw=.7);axes[1].set(ylabel='Corrected total (nT)',title='Flight37 — airborne corrected trace');fmt=ScalarFormatter(useOffset=False);fmt.set_scientific(False);axes[1].yaxis.set_major_formatter(fmt)
    f=curves[39];axes[2].plot(f.t,f.corrected_total_nt/1000,color='#236b99',lw=.7);axes[2].axvspan(5,10,color='#82b493',alpha=.2);axes[2].set(ylabel='Corrected total (µT)',title='Flight39 — green: descriptive 5–10s plateau, not motion-qualified quiet')
    for ax in axes:ax.set_xlabel('Session time (s)');ax.grid(alpha=.2)
    fig.suptitle('Revised results — native disjoint pairs, no additional smoothing; Flight38 parameters only',fontsize=15)
    fig.savefig(DEST/'revised_flight_totals.png',dpi=155);plt.close(fig)
    fig,ax=plt.subplots(figsize=(13,5),layout='constrained')
    x=np.arange(len(q));means=q.mean_nt.to_numpy()
    ax.errorbar(x,means,yerr=q.sd_nt,fmt='o',capsize=4,label='Mean ± observed SD',color='#236b99')
    for i,r in enumerate(q.itertuples()):ax.plot([i,i],[min(r.conditional_model_low_nt,r.mean_nt),max(r.conditional_model_high_nt,r.mean_nt)],color='#bb823c',lw=5,alpha=.4)
    ax.plot([],[],color='#bb823c',lw=5,alpha=.4,label='Conditional model-only bootstrap range; not total accuracy')
    ax.set(xticks=x,xticklabels=[f'{int(r.start_s)}–{int(r.end_s)}s\n{r.height_m:.2f}m' for r in q.itertuples()],ylabel='Revised total field (nT)',title='Flight37 — revised quiet-window results');ax.legend(fontsize=9);ax.grid(alpha=.2)
    fmt=ScalarFormatter(useOffset=False);fmt.set_scientific(False);ax.yaxis.set_major_formatter(fmt)
    fig.savefig(DEST/'revised_quiet_totals.png',dpi=160);plt.close(fig)
    def img(name):return '<img style="width:100%" alt="'+name+'" src="data:image/png;base64,'+base64.b64encode((DEST/name).read_bytes()).decode()+'">'
    report='<html lang="en"><meta charset="utf-8"><title>Revised calibration results</title><body style="font:17px/1.6 system-ui;max-width:1200px;margin:30px auto;padding:20px"><h1>Revised calibration and held-out flight results</h1><p>Cleaner Flight38 interval2–124.5s; gyro magnitude<60deg/s; globally disjoint raw SET/RESET pairs. All results use native samples with no extra smoothing. A positive-definite metric, determinant-one transform convention, and explicit convergence checks are used. Flights37/39 are untouched by fitting or model selection. This version supersedes earlier numerical estimates for this convention; prior outputs are retained.</p><p>No absolute reference exists: gain convention, spatial gradients and model bias remain unverified. No altitude or loaded-current correction is introduced.</p>'+img('revised_flight_totals.png')+img('revised_quiet_totals.png')+'<h2>Held-out flights: variation, not truth errors</h2>'+met.round(3).to_html(index=False)+'<h2>Calibration validation</h2>'+pd.DataFrame(validation).round(3).to_html(index=False)+'<h2>Quiet field totals</h2>'+q.drop(columns=['bootstrap_ranges_by_block_s']).round(3).to_html(index=False)+'<h2>Summary and uncertainty limits</h2><pre style="white-space:pre-wrap">'+json.dumps(summary,indent=2)+'</pre><h2>Model</h2><pre style="white-space:pre-wrap">'+json.dumps(model,indent=2)+'</pre><p>Reproduce using the project Python environment: revised_calibration.py. Synthetic known-offset recovery and determinant checks accompany this run. Failed or implausible validation/bootstrap fits are retained in status tables and not reported as successful estimates.</p></body></html>'
    (DEST/'REPORT.html').write_text(report)
    rng=np.random.default_rng(5);u=rng.normal(size=(300,3));u/=np.linalg.norm(u,axis=1)[:,None]
    truth=np.array([14.,7.,-2.]);test,ts=solve(41*u+truth)
    assert ts['accepted'] and np.allclose(test[:3],truth,atol=1e-5) and np.isclose(np.exp(test[8]),41,atol=1e-5)
    assert np.isclose(np.linalg.det(l),1) and len(boots)>=285
    print(json.dumps(model,indent=2));print(met.round(3).to_string(index=False));print(pd.DataFrame(validation).round(3).to_string(index=False));print(json.dumps(summary,indent=2))

if __name__=='__main__':main()
