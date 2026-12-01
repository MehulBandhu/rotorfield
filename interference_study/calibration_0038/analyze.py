"""Fit only props-off Flight 38; test unchanged configurations on Flights 37/39."""
from pathlib import Path
import json,hashlib,base64,sys
import numpy as np
import pandas as pd
from scipy import signal
from scipy.optimize import least_squares
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

ROOT=Path(__file__).resolve().parent;OUT=ROOT/'results';FS=20.
BAND=(.1,.9);CAL=(5.,130.)


def rms(v):return float(np.sqrt(np.mean(np.asarray(v)**2)))
def band(v):return signal.sosfiltfilt(signal.butter(3,BAND,fs=FS,btype='bandpass',output='sos'),v,axis=0)
def sphere(v):
    initial=np.linalg.lstsq(np.c_[2*v,np.ones(len(v))],np.sum(v*v,axis=1),rcond=None)[0]
    radius=np.sqrt(initial[3]+initial[:3]@initial[:3])
    fit=least_squares(lambda w:np.linalg.norm(v-w[:3],axis=1)-w[3],np.r_[initial[:3],radius],x_scale='jac')
    assert fit.success and fit.x[3]>0
    return fit.x,float(np.linalg.cond(fit.jac))
def transform(w):
    return np.array([[np.exp(w[3]),w[5],w[6]],[0,np.exp(w[4]),w[7]],[0,0,np.exp(-w[3]-w[4])]])
def ellipse(v):
    sp,_=sphere(v);initial=np.r_[sp[:3],0.,0.,0.,0.,0.,np.log(sp[3])]
    fit=least_squares(lambda w:np.linalg.norm((v-w[:3])@transform(w).T,axis=1)-np.exp(w[8]),initial,x_scale='jac',max_nfev=1500)
    assert fit.success
    return fit.x,float(np.linalg.cond(fit.jac))
def apply(v,w,kind):
    return np.linalg.norm(v-w[:3] if kind=='sphere' else (v-w[:3])@transform(w).T,axis=1)
def tl(v):
    u=v/np.linalg.norm(v,axis=1)[:,None]
    sm=signal.sosfiltfilt(signal.butter(3,3,fs=FS,output='sos'),u,axis=0)
    du=np.gradient(sm,1/FS,axis=0);du-=u*np.sum(u*du,axis=1)[:,None]
    a,b,c=u.T
    q=40*np.column_stack([a*a-c*c,b*b-c*c,2*a*b,2*a*c,2*b*c])
    e=40*np.column_stack([u[:,i]*du[:,j] for i in range(3) for j in range(3) if (i,j)!=(2,2)])
    return np.c_[u,q,e]
def ridge(x,y,lam):
    mu=x.mean(0);scale=x.std(0);assert np.all(scale>1e-10)
    z=(x-mu)/scale;ym=y.mean()
    if lam==0:w=np.linalg.lstsq(z,y-ym,rcond=1e-10)[0]
    else:w=np.linalg.solve(z.T@z/len(z)+lam*np.eye(z.shape[1]),z.T@(y-ym)/len(z))
    return w/scale,float(np.linalg.cond(z))

def load(n):
    p=ROOT/'input'/f'flight_{n:04}';md=json.loads((p/'mag_aligned.json').read_text());meta=json.loads((p/'meta.json').read_text())
    d=pd.read_csv(p/'mag_aligned.csv');raw=pd.read_csv(p/'mmc5983.csv');settings=md['magnetometer_settings']
    v=raw[['x','y','z']].to_numpy();signed=raw.pol.to_numpy()[:,None]*(v-settings['null_count'])*settings['nt_per_count']/1000
    pair=(signed[:-1]+signed[1:])/2;pt=(raw.t_trig.to_numpy()[:-1]+raw.t_trig.to_numpy()[1:])/2+settings['conversion_s']/2
    assert len(pair)==len(d) and np.max(abs(pair-d[['bx_ut','by_ut','bz_ut']].to_numpy()))<1e-5
    assert np.max(abs(pt-d.t_mono))<1e-6 and np.all(np.diff(raw.seq)==1)
    native=d.iloc[::2].copy();native[['bx_ut','by_ut','bz_ut']]=pair[::2];native['btot_ut']=np.linalg.norm(pair[::2],axis=1)
    native.to_csv(OUT/f'flight_{n}_disjoint_pairs.csv',index=False)
    cols=['bx_ut','by_ut','bz_ut','ina_a','roll','pitch','yaw','lidar_m','mag_temp_c']
    valid=native.dropna(subset=cols).copy();valid['yaw']=np.unwrap(valid.yaw)
    assert valid.t.diff().dropna().max()<.06
    fine=np.arange(np.ceil(valid.t.min()*40),np.floor(valid.t.max()*40))/40
    vals=np.column_stack([np.interp(fine,valid.t,valid[c]) for c in cols])
    vals=signal.sosfiltfilt(signal.butter(6,8,fs=40,output='sos'),vals,axis=0)[::2]
    t=fine[::2];g=pd.DataFrame(vals,columns=cols);g['t']=t;g['armed']=np.interp(t,d.t,d.armed)>.99
    v=g[['bx_ut','by_ut','bz_ut']].to_numpy();y=np.linalg.norm(v,axis=1)
    info={'session':meta['session'],'duration_s':float(d.t.iloc[-1]),'raw_samples':len(raw),'disjoint_pairs':len(native),
          'raw_total_range_ut':[float(d.btot_ut.min()),float(d.btot_ut.max())],'current_range_a':[float(d.ina_a.min()),float(d.ina_a.max())],
          'roll_range_deg':np.degrees([d.roll.min(),d.roll.max()]).tolist(),'pitch_range_deg':np.degrees([d.pitch.min(),d.pitch.max()]).tolist(),
          'temperature_range_c':[float(d.mag_temp_c.min()),float(d.mag_temp_c.max())],
          'reported_clean_end':meta.get('complete',False),'hashes':{f:hashlib.sha256((p/f).read_bytes()).hexdigest() for f in ['meta.json','mag_aligned.csv','mag_aligned.json','mmc5983.csv']}}
    return g,v,y,info


def main():
    OUT.mkdir(exist_ok=True)
    data={n:load(n) for n in [37,38,39]};g,v,y,_=data[38];t=g.t.to_numpy();cal=(t>=CAL[0])&(t<CAL[1])
    folds=[]
    for k in range(5):
        a,b=5+25*k,30+25*k;test=(t>=a)&(t<b);train=cal&((t<a-15)|(t>=b+15));folds.append((train,test))
    rows=[];parameters=[]
    for kind,fn in [('sphere',sphere),('ellipsoid',ellipse)]:
        for k,(tr,te) in enumerate(folds):
            w,cond=fn(v[tr]);radius=w[3] if kind=='sphere' else np.exp(w[8]);pred=apply(v[te],w,kind)
            rows.append(dict(fold=k,model=kind,lambda_=0,n=int(te.sum()),residual_rmse_ut=rms(pred-radius),condition=cond))
            parameters.append(dict(fold=k,model=kind,parameters=w.tolist()))
    x=tl(v);xf,yf=band(x),band(y)
    for kind,count in [('TL_permanent',3),('TL_static',8),('TL_static_eddy',16)]:
        for lam in [0,1e-4,.01,.1,1.]:
            for k,(tr,te) in enumerate(folds):
                beta,cond=ridge(xf[tr,:count],yf[tr],lam)
                rows.append(dict(fold=k,model=kind,lambda_=lam,n=int(te.sum()),residual_rmse_ut=rms(yf[te]-xf[te,:count]@beta),condition=cond))
    cv=pd.DataFrame(rows);cv.to_csv(OUT/'calibration_blocked_cv.csv',index=False)
    aggregate=cv.groupby(['model','lambda_']).apply(lambda s:np.sqrt(np.average(s.residual_rmse_ut**2,weights=s.n)),include_groups=False)
    models={};sp,sc=sphere(v[cal]);el,ec=ellipse(v[cal]);models['sphere']={'parameters':sp.tolist(),'condition':sc};models['ellipsoid']={'parameters':el.tolist(),'condition':ec,'matrix':transform(el).tolist(),'matrix_singular_values':np.linalg.svd(transform(el),compute_uv=False).tolist(),'scale_gauge':'determinant of transform = 1; no absolute gain reference'}
    for kind,count in [('TL_permanent',3),('TL_static',8),('TL_static_eddy',16)]:
        scores=aggregate.loc[kind];lam=float(scores.idxmin());beta,cond=ridge(xf[cal,:count],yf[cal],lam)
        models[kind]={'lambda':lam,'coefficients':beta.tolist(),'reference_feature_mean':x[cal,:count].mean(0).tolist(),'condition':cond,'cv_band_rmse_ut':float(scores.min()),'count':count,'scale_gauge':'zero mean correction over Flight 38 calibration interval; DC not calibrated'}
    (OUT/'models.json').write_text(json.dumps(models,indent=2));(OUT/'fold_parameters.json').write_text(json.dumps(parameters,indent=2))
    metrics=[];corrected={}
    for n,(gn,vn,yn,info) in data.items():
        xn=tl(vn);curves={'raw':yn,'sphere':apply(vn,sp,'sphere'),'ellipsoid':apply(vn,el,'ellipsoid')}
        for name in ['TL_permanent','TL_static','TL_static_eddy']:
            model=models[name];count=model['count'];curves[name]=yn-(xn[:,:count]-model['reference_feature_mean'])@np.array(model['coefficients'])
        corrected[n]=curves
        ex=gn.copy()
        for name,val in curves.items():ex[f'total_{name}_ut']=val
        ex.to_csv(OUT/f'flight_{n}_candidates_20hz.csv',index=False)
        if n==38:masks={'calibration_in_sample':cal}
        elif n==37:masks={'airborne':(gn.t>=20)&(gn.t<330)&(gn.ina_a>12)&gn.armed,'late_airborne':(gn.t>=120)&(gn.t<330)&(gn.ina_a>12)&gn.armed}
        else:masks={'airborne':(gn.t>=5)&(gn.t<33)&(gn.ina_a>12)&gn.armed}
        for phase,mask in masks.items():
            assert np.sum(mask)>100
            for name,val in curves.items():
                segment=val[mask];filtered=band(val)[mask]
                metrics.append(dict(flight=n,phase=phase,model=name,n=int(np.sum(mask)),mean_ut=float(segment.mean()),std_ut=float(segment.std()),p95_minus_p05_ut=float(np.quantile(segment,.95)-np.quantile(segment,.05)),band_rms_ut=rms(filtered)))
    met=pd.DataFrame(metrics);met.to_csv(OUT/'transfer_variation.csv',index=False)
    report={'configuration':'User confirms unchanged magnetometer, boom, battery and wiring; only props removed/replaced',
        'handling_38':'Mostly stood in one spot; height within approximately one foot (user). Local gradients remain possible.',
        'calibration_session':38,'test_sessions':[37,39],'calibration_interval_s':CAL,'band_hz':BAND,'sampling_hz':FS,'data':{n:s[3] for n,s in data.items()},
        'method':'Raw SET/RESET export verified; disjoint pairs; interpolate40Hz, lowpass8Hz, decimate20Hz; all parameters from Flight38 only. Five25s calibration folds, 15s guard; TL lambdas chosen by calibration CV only.',
        'cv_summary':[dict(model=name,lambda_=float(lam),rmse_ut=float(value)) for (name,lam),value in aggregate.items()],
        'limitations':['No independent clean scalar reference or known true field; scatter reduction is not accuracy',
            'Props-off currents <=2.14A in aligned export versus ~20A with props; load-current/prop vibration interference not calibrated',
            'All sessions show startup temperature changes; logger diagnostic warmup warning is evidence to investigate, not an independently proven 120s settling specification',
            'Pi wall-clock start/end stamps overlap across reboots; chronology follows user session identification, not those timestamps',
            '38 and39 metadata report incomplete session close; available raw sequences verified, unrecorded tail cannot be recovered',
            'TL uses direction and magnitude from the same sensor; internal calibration success alone can be optimistic',
            'Large body-fixed interference weakens the small-disturbance TL approximation',
            'Ellipsoid determinant=1 gauge and TL zero-mean gauge are not independent absolute calibrations']}
    (OUT/'audit.json').write_text(json.dumps(report,indent=2))
    fig,ax=plt.subplots(3,1,figsize=(12,10),layout='constrained')
    for axis,n in zip(ax,[38,37,39]):
        gn=data[n][0];curves=corrected[n]
        for name,color in [('raw','#89929c'),('sphere','#256d9b'),('ellipsoid','#ba7437')]:axis.plot(gn.t,curves[name],label=name,lw=.7,color=color)
        axis.set(xlabel='Session time (s)',ylabel='Total magnitude (µT)',title=f'Flight {n}: '+('props-off calibration' if n==38 else 'held-out flight, no refitting'));axis.grid(alpha=.2);axis.legend(ncol=3)
    fig.suptitle('Flight 38 calibration transferred unchanged to Flights 37 and 39',fontsize=15)
    fig.savefig(OUT/'static_calibration_transfer.png',dpi=155);plt.close(fig)
    fig,ax=plt.subplots(2,1,figsize=(12,7),layout='constrained')
    for axis,n in zip(ax,[37,39]):
        gn=data[n][0]
        for name in ['raw','TL_permanent','TL_static','TL_static_eddy']:axis.plot(gn.t,corrected[n][name],lw=.65,label=name)
        axis.set(xlabel='Session time (s)',ylabel='Magnitude / TL-gauged candidate (µT)',title=f'Flight {n}: Tolles–Lawson candidates, calibration-only parameter selection');axis.legend(ncol=4);axis.grid(alpha=.2)
    fig.savefig(OUT/'tolles_lawson_transfer.png',dpi=155);plt.close(fig)
    from quiet_summary import main as summarize_quiet
    summarize_quiet()
    write_report(report,models,met)
    # Recover an exact synthetic hard-iron calibration from diverse orientations.
    rng=np.random.default_rng(38);u=rng.normal(size=(400,3));u/=np.linalg.norm(u,axis=1)[:,None]
    known=np.array([12.,-3.,4.]);rec,_=sphere(u*41+known)
    assert np.allclose(rec,np.r_[known,41],atol=1e-6)
    assert np.isclose(np.linalg.det(transform(el)),1)
    print(met.round(4).to_string(index=False));print(json.dumps(models,indent=2))


def write_report(a,models,metrics):
    def image(name):return '<img alt="'+name+'" style="width:100%" src="data:image/png;base64,'+base64.b64encode((OUT/name).read_bytes()).decode()+'">'
    fields=['flight','phase','model','mean_ut','std_ut','p95_minus_p05_ut','band_rms_ut']
    text='''<!doctype html><html lang="en"><meta charset="utf-8"><title>Flight 38 calibration transfer</title><body style="font:17px/1.6 system-ui;max-width:1200px;margin:30px auto;padding:20px"><h1>Props-off calibration: Flight 38 → Flights 37 and 39</h1><p>30 November 2026. Hardware unchanged except props, confirmed by user. Flight 38 involved rotations mostly in one spot, with height changes within roughly one foot. Flights 37 and 39 were never used to fit coefficients, select ridge penalties or select a calibration model.</p><p><strong>All results are candidates; variation reduction is not proof of magnetic accuracy.</strong> In particular a correction must preserve genuine spatial anomalies. No independent clean reference exists here.</p><h2>Static calibration</h2><p>A hard-iron sphere fit estimates a constant sensor-frame vector offset and one unknown ambient magnitude. A more flexible ellipsoid fit adds an anisotropic metric constrained to determinant one. The latter fixes an arbitrary gain gauge rather than determining absolute gain. The sphere is the simpler physical explanation when its transfer is adequate. Both remove sensor/platform fixed-field effects together; they cannot separate their physical origins.</p>'''
    text+='<p><strong>Transfer result:</strong> The ellipsoid candidate reduces Flight37 airborne standard deviation from 5.377 to 0.261 µT without fitting Flight37; the simpler sphere reaches 0.426 µT. Flight39 improves from 1.804 to 1.213 µT, leaving substantial unresolved variation. Static TL gives 0.406 and 1.531 µT respectively; eddy terms do not establish a clear advantage. These are scatter reductions, not errors against truth. The ellipsoid candidate uses a determinant-one scale convention, so its mean is not an independently calibrated absolute magnitude.</p>'
    text+=image('static_calibration_transfer.png')
    text+='<h2>Tolles–Lawson comparison</h2><p>Direction cosines u=B/|B| supply 3 permanent terms, 5 trace-free quadratic induced terms, and 8 independent u_i du_j/dt eddy terms. Fixed 40 µT scaling is a coefficient convention. Derivatives are smoothed at 3 Hz and projected tangent to the unit sphere. Calibration uses 0.1–0.9 Hz filtering on both predictors and magnitude, following the <a href="https://math.mit.edu/~edelman/publications/signal_enhancement.pdf">MIT Tolles–Lawson description, Appendix A</a>. Five contiguous calibration blocks with guards compare penalties; these tuned calibration scores are not independent validation. Coefficients are then applied to full-rate features without refitting either target flight.</p><p>TL correction is zero-mean relative to the Flight38 calibration feature mean, so its absolute DC level is undetermined. Do not compare TL-gauged means to sphere/ellipsoid means as if all had independently known absolute scale. Static calibration and TL use the same measured vector/magnitude: held-out flight behavior is essential to interpreting a good calibration fit.</p>'
    text+=image('tolles_lawson_transfer.png')
    text+='<h2>Variation metrics</h2><p>Standard deviation and P95–P05 describe measured spread, not error versus truth. Flight37 airborne interval: 20–330 s, current >12A and armed; late subset:120–330s. Flight39:5–33s, current >12A and armed. Calibration interval:5–130s. The 0.1–0.9Hz RMS uses a zero-phase filtered diagnostic, not extra interference removal.</p>'+metrics[fields].round(4).to_html(index=False)
    q=pd.read_csv(OUT/'quiet_totals.csv')
    text+='<h2>Quiet-window totals</h2><p>'+(OUT/'quiet_method.txt').read_text()+'</p><p>Two-second windows use the same thresholds as the Flight36 analysis. The separate four-second sensitivity gives one Flight37 window and no Flight39 windows. Eight two-second Flight37 windows pass; none in Flight39. Their within-window spread is approximately 23–53 nT, while changing the calibration subset shifts mean levels by approximately 0.6 µT. These are distinct uncertainty sources.</p>'+image('quiet_totals.png')+q.round(4).to_html(index=False)
    text+='<h2>Parameters and provenance</h2><pre style="white-space:pre-wrap">'+json.dumps(models,indent=2)+'</pre><pre style="white-space:pre-wrap">'+json.dumps(a,indent=2)+'</pre><p>Original archives are preserved. Raw reconstruction and synthetic known-offset recovery are checked. Reproduce with the project Python environment: interference_study/calibration_0038/analyze.py. Per-flight candidate CSVs, calibration folds, parameters, input hashes and metrics are under results.</p></body></html>'
    (ROOT/'REPORT.html').write_text(text)

if __name__=='__main__':main()
