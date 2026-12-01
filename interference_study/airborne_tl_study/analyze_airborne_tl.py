"""Powered-flight TL feasibility, training-only selection, and cross-flight transfer."""
from pathlib import Path
import hashlib,json,itertools,zipfile
import numpy as np
import pandas as pd
from scipy import signal
from scipy.spatial import cKDTree
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

ROOT=Path(__file__).resolve().parent;OUT=ROOT/'results';FIG=ROOT/'figures'
PROTOCOL=json.loads((ROOT/'PROTOCOL.json').read_text())
FS=20.;RIDGES=PROTOCOL['ridge_grid'];FLIGHTS=[37,41,42,43]
CALPATH=ROOT.parent/'calibration_0038/results/revised_calibration/model.json'
cal=json.loads(CALPATH.read_text());OFFSET=np.array(cal['offset_ut']);L=np.array(cal['matrix'])
SOURCES={n:(OUT/'flight_37_native.csv' if n==37 else ROOT.parent/f'flights_0041_0043/results/flight_{n}_native.csv') for n in FLIGHTS}
MODELS=dict(raw_TL_static=('raw',8),raw_TL_full=('raw',16),residual_current=('cal_current',3),
    residual_TL_static=('cal',8),residual_TL_full=('cal',16),residual_TL_full_current=('cal',19))
BASE_NAMES=['ux','uy','uz','40*(ux²−uz²)','40*(uy²−uz²)','80*ux*uy','80*ux*uz','80*uy*uz']
BASE_NAMES += [f'40*u{i}*du{j}/dt' for i in 'xyz' for j in 'xyz' if (i,j)!=('z','z')]
BASE_NAMES += [f'(I−20A)*u{i}' for i in 'xyz']
DATA={};selection=[];telemetry=[]

def filter_band(x):return signal.sosfiltfilt(signal.butter(3,[.1,.9],fs=FS,btype='bandpass',output='sos'),x,axis=0)
def features(v,current):
    u=v/np.linalg.norm(v,axis=1)[:,None]
    smooth=signal.sosfiltfilt(signal.butter(3,3,fs=FS,output='sos'),u,axis=0)
    du=np.gradient(smooth,1/FS,axis=0);du-=u*np.sum(u*du,axis=1)[:,None]
    x,y,z=u.T
    q=40*np.column_stack([x*x-z*z,y*y-z*z,2*x*y,2*x*z,2*y*z])
    e=40*np.column_stack([u[:,i]*du[:,j] for i in range(3) for j in range(3) if (i,j)!=(2,2)])
    return np.c_[u,q,e,(current-20)[:,None]*u],u

def fit(x,y,lam):
    scale=np.sqrt(np.mean(x*x,axis=0));scale=np.maximum(scale,1e-10);z=x/scale
    if lam==0:b=np.linalg.lstsq(z,y,rcond=1e-10)[0]
    else:b=np.linalg.solve(z.T@z/len(z)+lam*np.eye(z.shape[1]),z.T@y/len(z))
    return b/scale,scale

def diagnose(x):
    scale=np.maximum(np.sqrt(np.mean(x*x,axis=0)),1e-10);s=np.linalg.svd(x/scale,compute_uv=False)
    return dict(columns=x.shape[1],numerical_rank=int(np.sum(s>s[0]*1e-8)),effective_rank_1pct=int(np.sum(s>s[0]*.01)),
        standardized_condition=float(s[0]/max(s[-1],1e-15)),normalized_singular_values=(s/s[0]).tolist())

def cv_folds(t,train):
    folds=[]
    for group in np.unique(np.floor(t[train]/20).astype(int)):
        lo,hi=group*20,(group+1)*20
        te=train&(t>=lo)&(t<hi);tr=train&((t<lo-15)|(t>=hi+15))
        if te.sum()>=100 and tr.sum()>=400:folds.append((int(group),tr,te))
    return folds

for n in FLIGHTS:
    d=pd.read_csv(SOURCES[n]);vr=d[['bx_ut','by_ut','bz_ut']].to_numpy()
    eligible=[]
    for lo in np.arange(0,np.floor(d.t.max())-29,5):
        s=d[d.t.between(lo,lo+30,inclusive='left')]
        xy=s[['east_m','north_m']].dropna().to_numpy()
        span=float(np.max(np.linalg.norm(xy-np.median(xy,axis=0),axis=1))) if len(xy) else np.inf
        fields=['height_m','discharge_a','armed','roll_deg','pitch_deg','yaw_deg','gps_speed_m_s']
        conditions=dict(count=len(s)>=1000,finite=s[fields].notna().all(axis=1).mean()>=.95,
            native_gaps=s.t.diff().max()<=.1,powered=(s.armed==1).all() and (s.discharge_a>12).all(),
            height_coverage=s.height_m.notna().mean()>=.95,height_p10=s.height_m.quantile(.1)>=1.5,
            height_median=s.height_m.median()>=2,height_spread=s.height_m.quantile(.9)-s.height_m.quantile(.1)<=.6,
            gps_speed=s.gps_speed_m_s.median()<=.5,gps_coverage=len(xy)>=.9*len(s),gps_radius=span<=3,
            gps_reported_accuracy=s.gps_hacc_m.median()<=3)
        ok=all(conditions.values());row=dict(flight=n,start_s=float(lo),end_s=float(lo+30),accepted=ok,
            height_m=float(s.height_m.median()),height_p90_p10_m=float(s.height_m.quantile(.9)-s.height_m.quantile(.1)),
            gps_radial_m=span,failed=';'.join(k for k,v in conditions.items() if not v))
        selection.append(row)
        if ok:eligible.append((float(lo),float(lo+30)))
    valid=d[['bx_ut','by_ut','bz_ut','discharge_a']].notna().all(axis=1)
    z=d[valid];assert z.t.diff().dropna().max()<.1
    fine=np.arange(np.ceil(z.t.iloc[0]*40),np.floor(z.t.iloc[-1]*40))/40
    vals=np.column_stack([np.interp(fine,z.t,z[c]) for c in ['bx_ut','by_ut','bz_ut','discharge_a']])
    vals=signal.sosfiltfilt(signal.butter(6,8,fs=40,output='sos'),vals,axis=0)[::2];t=fine[::2]
    v=vals[:,:3];I=vals[:,3];vc=(v-OFFSET)@L.T
    xr,ur=features(v,I);xc,uc=features(vc,I)
    yr=np.linalg.norm(v,axis=1)*1000;yc=np.linalg.norm(vc,axis=1)*1000
    train=np.zeros(len(t),bool)
    for lo,hi in eligible:train|=(t>=lo)&(t<hi)
    h=np.interp(t,d.t,d.height_m);armed=np.interp(t,d.t,d.armed)
    # No test-flight centering or coefficient adjustment.
    test=(h>=2)&(armed>.99)&(I>12)
    in_span=np.interp(t,d.t,d.in_flight_span.astype(float))>.99;test&=in_span
    train&=test
    folds=cv_folds(t,train)
    runs=[];ss=np.flatnonzero(np.diff(np.r_[False,train,False].astype(int))==1);ee=np.flatnonzero(np.diff(np.r_[False,train,False].astype(int))==-1)
    for a,b in zip(ss,ee):runs.append([float(t[a]),float(t[b-1]+1/FS)])
    telemetry.append(dict(flight=n,eligible_30s_windows=len(eligible),unique_calibration_s=float(train.sum()/FS),
        calibration_runs_s=runs,cv_folds=len(folds),can_fit=bool(train.sum()>=800 and len(folds)>=2),
        median_current_a=float(np.median(I[train])) if train.any() else None,
        roll_range_deg=float(np.ptp(np.interp(t[train],d.t,d.roll_deg))) if train.any() else None,
        pitch_range_deg=float(np.ptp(np.interp(t[train],d.t,d.pitch_deg))) if train.any() else None,
        yaw_range_deg=float(np.ptp(np.interp(t[train],d.t,d.yaw_deg))) if train.any() else None))
    DATA[n]=dict(t=t,I=I,h=h,raw=yr,cal=yc,Xraw=xr,Xcal=xc,Uraw=ur,Ucal=uc,
        BFraw=filter_band(yr),BFcal=filter_band(yc),BXraw=filter_band(xr),BXcal=filter_band(xc),
        train=train,test=test,folds=folds,eligible=eligible)

pd.DataFrame(selection).to_csv(OUT/'window_scan.csv',index=False)
(OUT/'telemetry_eligibility.json').write_text(json.dumps(telemetry,indent=2))
print('Eligibility:',json.dumps(telemetry),flush=True)

def getx(a,model,band=False):
    kind,count=MODELS[model];prefix='BX' if band else 'X';base=a[prefix+('raw' if kind=='raw' else 'cal')]
    return base[:,16:19] if kind=='cal_current' else base[:,:count]
def gety(a,model,band=False):return a[('BF' if band else '')+('raw' if MODELS[model][0]=='raw' else 'cal')]

def evaluation(a,pred,mask):
    v=pred[mask];b=a['cal'][mask];r=filter_band(pred)[mask]
    return dict(n=int(mask.sum()),duration_s=float(mask.sum()/FS),mean_nt=float(v.mean()),sd_nt=float(v.std(ddof=1)),
        band_rms_nt=float(np.sqrt(np.mean(r*r))),ellipsoid_sd_nt=float(b.std(ddof=1)),
        ellipsoid_band_rms_nt=float(np.sqrt(np.mean(a['BFcal'][mask]**2))),mean_shift_from_ellipsoid_nt=float(v.mean()-b.mean()))

scores=[];models={};metrics=[];diagnostics=[];predictions={};coefficients=[];promoted={};cvdetail=[]
for n in FLIGHTS:
    a=DATA[n];tr=a['train'];folds=a['folds'];elig=next(r for r in telemetry if r['flight']==n)
    if not elig['can_fit']:continue
    null_sse=sum(float(np.sum(a['BFcal'][te]**2)) for _,_,te in folds)
    cvn=sum(int(te.sum()) for _,_,te in folds);null=np.sqrt(null_sse/cvn)
    local_scores={}
    for model in MODELS:
        x=getx(a,model,True);y=gety(a,model,True);diag=diagnose(x[tr]);diagnostics.append(dict(train_flight=n,model=model,**diag))
        trial=[]
        for lam in RIDGES:
            sse=0.;count=0
            for group,fitmask,testmask in folds:
                beta,_=fit(x[fitmask],y[fitmask],lam);e=y[testmask]-x[testmask]@beta
                sse+=float(e@e);count+=len(e)
                cvdetail.append(dict(train_flight=n,model=model,ridge=lam,fold=group,n=len(e),rmse_nt=float(np.sqrt(np.mean(e*e)))))
            trial.append((np.sqrt(sse/count),lam))
        cv,lam=min(trial);beta,scale=fit(x[tr],y[tr],lam);X=getx(a,model)
        reference=X[tr].mean(axis=0)
        entry=dict(train_flight=n,model=model,ridge=lam,cv_band_rmse_nt=float(cv),null_ellipsoid_cv_band_rmse_nt=float(null),
            improvement_vs_ellipsoid_cv_pct=float(100*(1-cv/null)),coefficients=beta.tolist(),feature_scale=scale.tolist(),
            reference_feature_mean=reference.tolist(),diagnostics=diag,
            field_level_gauge='Zero mean correction over training samples only. Test flights never recentered; absolute DC remains uncalibrated.')
        models[f'{n}_{model}']=entry;scores.append({k:v for k,v in entry.items() if k not in ['coefficients','feature_scale','reference_feature_mean','diagnostics','field_level_gauge']})
        local_scores[model]=cv
        names=BASE_NAMES[16:19] if model=='residual_current' else BASE_NAMES[:MODELS[model][1]]
        for name,b in zip(names,beta):coefficients.append(dict(train_flight=n,model=model,feature=name,coefficient=b))
        for target,b in DATA.items():
            xx=getx(b,model);pred=gety(b,model)-(xx-reference)@beta
            predictions[(n,model,target)]=pred
            um='Uraw' if MODELS[model][0]=='raw' else 'Ucal';near=cKDTree(a[um][tr]).query(b[um])[0]
            angle=np.degrees(2*np.arcsin(np.clip(near/2,0,1)))
            for phase,mask in [('high_airborne',b['test']),('eligible_steady',b['train']),('direction_supported',b['test']&(angle<=5))]:
                if mask.sum()<100:continue
                metrics.append(dict(train_flight=n,test_flight=target,model=model,phase=phase,is_heldout=target!=n,
                    direction_supported_fraction=float(np.mean(angle[mask]<=5)),**evaluation(b,pred,mask)))
    candidates={m:s for m,s in local_scores.items() if m.startswith('residual_') and s<=.9*null}
    promoted[n]=min(candidates,key=candidates.get) if candidates else 'ellipsoid_baseline'
    print(f'Train{n}: residual candidate selected only by training CV: {promoted[n]}',flush=True)

pd.DataFrame(scores).to_csv(OUT/'training_cv_summary.csv',index=False)
pd.DataFrame(cvdetail).to_csv(OUT/'training_cv_folds.csv',index=False)
pd.DataFrame(metrics).to_csv(OUT/'cross_flight_metrics.csv',index=False)
pd.DataFrame(coefficients).to_csv(OUT/'coefficients.csv',index=False)
(OUT/'models.json').write_text(json.dumps(models,indent=2))
(OUT/'identifiability.json').write_text(json.dumps(diagnostics,indent=2))
(OUT/'training_selected_models.json').write_text(json.dumps(promoted,indent=2))
# Conditional block-bootstrap sensitivity; resample aligned band-feature/target rows jointly.
bootstrap=[];rng=np.random.default_rng(373843)
for n,chosen in promoted.items():
    if chosen=='ellipsoid_baseline':continue
    a=DATA[n];tr=a['train'];idx=np.flatnonzero(tr);entry=models[f'{n}_{chosen}'];bx=getx(a,chosen,True);by=gety(a,chosen,True)
    starts=np.array([i for i in idx if i+120<=len(tr) and tr[i:i+120].all()])
    if not len(starts):continue
    bs=[]
    for _ in range(80):
        ix=np.concatenate([np.arange(k,k+120) for k in rng.choice(starts,int(np.ceil(len(idx)/120)),replace=True)])[:len(idx)]
        beta,_=fit(bx[ix],by[ix],entry['ridge']);bs.append(beta)
    bs=np.asarray(bs);np.savez(OUT/f'bootstrap_train_{n}.npz',coefficients=bs)
    for target,b in DATA.items():
        if target==n:continue
        mask=b['test'];X=getx(b,chosen)[mask]-np.array(entry['reference_feature_mean'])
        pred=gety(b,chosen)[mask,None]-X@bs.T
        means=pred.mean(0);sds=pred.std(0,ddof=1)
        bootstrap.append(dict(train_flight=n,test_flight=target,model=chosen,
            conditional_mean_low_nt=float(np.percentile(means,2.5)),conditional_mean_high_nt=float(np.percentile(means,97.5)),
            conditional_sd_low_nt=float(np.percentile(sds,2.5)),conditional_sd_high_nt=float(np.percentile(sds,97.5))))
pd.DataFrame(bootstrap).to_csv(OUT/'conditional_bootstrap_transfer.csv',index=False)

plt.rcParams.update({'font.family':'Helvetica','font.size':9,'axes.labelsize':10,'legend.fontsize':8,
    'axes.linewidth':.7,'xtick.direction':'in','ytick.direction':'in','xtick.top':True,'ytick.right':True,
    'legend.frameon':False,'svg.fonttype':'none'})
for n,a in DATA.items():
    fig,ax=plt.subplots(figsize=(150/25.4,90/25.4));fig.subplots_adjust(left=.14,right=.97,bottom=.19,top=.96)
    ax.plot(a['t'],a['h'],color='#555555',lw=.65,label='Projected lidar height')
    for k,(lo,hi) in enumerate(a['eligible']):ax.axvspan(lo,hi,color='#0072b2',alpha=.09,label='Telemetry-eligible30s window' if k==0 else None)
    ax.set(xlabel='Recording time (s)',ylabel='Height above local ground (m)',title=f'Flight {n}');ax.legend(loc='upper right')
    fig.savefig(FIG/f'flight_{n}_eligibility.png',dpi=180);plt.close(fig)

met=pd.DataFrame(metrics)
for n,chosen in promoted.items():
    if chosen=='ellipsoid_baseline':continue
    for target in FLIGHTS:
        if target==n:continue
        b=DATA[target];pred=predictions[(n,chosen,target)];test=b['test']
        fig,ax=plt.subplots(figsize=(150/25.4,90/25.4));fig.subplots_adjust(left=.18,right=.97,bottom=.19,top=.96)
        ax.plot(b['t'],np.where(test,b['cal'],np.nan),color='#999999',lw=.7,label='Fixed Flight38 ellipsoid')
        ax.plot(b['t'],np.where(test,pred,np.nan),color='#d55e00',lw=.8,label=f'{chosen}, trained on{n}')
        ax.set(xlabel=f'Flight {target} recording time (s)',ylabel='Conditional corrected total (nT)')
        ax.ticklabel_format(axis='y',style='plain',useOffset=False);ax.legend(loc='best')
        fig.savefig(FIG/f'train_{n}_test_{target}.png',dpi=180);plt.close(fig)

# Snapshot results for interpretation; no automatic deployment of any coefficients.
summary=dict(telemetry_eligibility=telemetry,training_selected_models=promoted,
    calibration='Flight38 frozen static baseline; all TL/current fits use only the named powered training flight.',
    main_evaluation='All valid powered samples at projected height>=2m, same samples and20Hz8Hz-preprocessed data for every compared model.',
    limitations=['No independent scalar sensor or field reference; direction and scalar magnitude come from the same MMC5983MA.',
        'No certified constant-field calibration region; spatial/height/temperature changes may be absorbed as interference.',
        'Limited attitude coverage and correlated TL terms; numerical full rank does not establish confident physical coefficients.',
        'Current is total battery current, not individual motor orESC currents; it can be correlated with motion and real field.',
        'Bandpass residual fitting does not identify absolute field/DC, and coefficient gauge uses training data only.',
        'Cross-flight scatter reduction is a transfer diagnostic, not absolute accuracy or anomaly preservation proof.',
        'These flights have already been explored. This is retrospective held-out-from-fit validation, not a prospectively blind trial.',
        'Bootstrap is conditional on fixed model andridge, fixed static calibration, and the selected source flight; excludes total model/reference uncertainty.'],
    protocol_sha256=hashlib.sha256((ROOT/'PROTOCOL.json').read_bytes()).hexdigest(),
    source_sha256={str(p):hashlib.sha256(p.read_bytes()).hexdigest() for p in list(SOURCES.values())+[CALPATH]})
(OUT/'summary.json').write_text(json.dumps(summary,indent=2))
assert len(DATA)==4 and all(n!=43 for n in promoted)
assert len(scores)==6*len(promoted)
for n,a in DATA.items():
    for _,tr,te in a['folds']:assert not (tr&te).any()
    if a['train'].any():assert a['I'][a['train']].min()>12 and a['h'][a['train']].min()>=2
for key,entry in models.items():
    n=entry['train_flight'];a=DATA[n];x=getx(a,entry['model'])
    assert np.allclose(x[a['train']].mean(0),entry['reference_feature_mean'])
print('PASS:deduplicated training masks,guarded folds,source-only reference means,complete cross-flight comparisons.',flush=True)
print(pd.DataFrame(scores).to_string(index=False),flush=True)
print('Heldout selected residual models:',flush=True)
for n,chosen in promoted.items():
    if chosen!='ellipsoid_baseline':print(met[(met.train_flight==n)&(met.model==chosen)&met.is_heldout&(met.phase=='high_airborne')][['train_flight','test_flight','model','sd_nt','ellipsoid_sd_nt','band_rms_nt','ellipsoid_band_rms_nt','mean_shift_from_ellipsoid_nt','direction_supported_fraction']].to_string(index=False),flush=True)
