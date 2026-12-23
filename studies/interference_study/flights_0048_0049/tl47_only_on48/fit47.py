"""Fit and freeze using Flight47 raw paired vectors only. Never read Flight48 or Flight38."""
from pathlib import Path
import hashlib,json
import numpy as np
import pandas as pd
from scipy import signal
from scipy.optimize import least_squares

ROOT=Path(__file__).resolve().parent;PREV=ROOT.parents[1]/'flights_0044_0047';O=ROOT/'results';O.mkdir(parents=True,exist_ok=True)
FS=20.;RIDGES=[0,1e-6,1e-4,.01,.1,1,10,100]
def matrix(w):
    return np.array([[np.exp(w[3]),w[5],w[6]],[0,np.exp(w[4]),w[7]],[0,0,np.exp(-w[3]-w[4])]])
def solve(v):
    a=np.linalg.lstsq(np.c_[2*v,np.ones(len(v))],np.sum(v*v,axis=1),rcond=None)[0]
    sp=np.r_[a[:3],np.sqrt(a[3]+a[:3]@a[:3])]
    sphere=least_squares(lambda p:np.linalg.norm(v-p[:3],axis=1)-p[3],sp,x_scale='jac')
    assert sphere.success and sphere.x[3]>0
    initial=np.r_[sphere.x[:3],np.zeros(5),np.log(sphere.x[3])]
    r=least_squares(lambda w:np.linalg.norm((v-w[:3])@matrix(w).T,axis=1)-np.exp(w[8]),initial,x_scale='jac',max_nfev=1500)
    sv=np.linalg.svd(matrix(r.x),compute_uv=False);j=r.jac/np.maximum(np.linalg.norm(r.jac,axis=0),1e-15)
    assert r.success and np.linalg.matrix_rank(j,tol=1e-8)==9 and sv.min()>.5 and sv.max()<2
    np.testing.assert_allclose(np.linalg.det(matrix(r.x)),1,atol=1e-12)
    return r.x,dict(success=bool(r.success),jacobian_condition=float(np.linalg.cond(j)),singular_values=sv.tolist(),radius_nt=float(np.exp(r.x[8])*1000))
def transform(v,w):return (v-w[:3])@matrix(w).T
def feature_native(t,v):
    """Static terms native; smoothed unit-vector derivatives only, never smooth v before |v|."""
    norm=np.linalg.norm(v,axis=1);u=v/norm[:,None];x,y,z=u.T
    q=40*np.c_[x*x-z*z,y*y-z*z,2*x*y,2*x*z,2*y*z]
    fine=np.arange(np.ceil(t[0]*40),np.floor(t[-1]*40))/40
    unit=np.column_stack([np.interp(fine,t,u[:,i]) for i in range(3)])
    smooth=signal.sosfiltfilt(signal.butter(3,3,fs=40,output='sos'),unit,axis=0)
    du=np.gradient(smooth,1/40,axis=0)
    du=np.column_stack([np.interp(t,fine,du[:,i]) for i in range(3)])
    du-=u*np.sum(u*du,axis=1)[:,None]
    dynamic=40*np.column_stack([u[:,i]*du[:,j] for i in range(3) for j in range(3) if (i,j)!=(2,2)])
    return norm*1000,np.c_[u,q,dynamic]
def grid(t,y,X):
    fine=np.arange(np.ceil(t[0]*40),np.floor(t[-1]*40))/40
    a=np.column_stack([np.interp(fine,t,s) for s in np.c_[y,X].T])
    a=signal.sosfiltfilt(signal.butter(6,8,fs=40,output='sos'),a,axis=0)[::2]
    return fine[::2],a[:,0],a[:,1:]
def band(x):return signal.sosfiltfilt(signal.butter(3,[.1,.9],fs=FS,btype='bandpass',output='sos'),x,axis=0)
def fit(X,y,lam):
    scale=np.maximum(np.sqrt(np.mean(X*X,axis=0)),1e-10);z=X/scale
    b=np.linalg.lstsq(z,y,rcond=1e-10)[0] if lam==0 else np.linalg.solve(z.T@z/len(z)+lam*np.eye(z.shape[1]),z.T@y/len(z))
    return b/scale
def runmask(t,runs):
    mask=np.zeros(len(t),bool)
    for lo,hi in runs:mask|=(t>=lo-1e-8)&(t<hi-1e-8)
    return mask

def main():
    protocol={'source':47,'target':48,'no_38_data_or_parameters':True,
        'source_windows':'Reuse telemetry-only Flight47 eligibility runs, no new field-based selection; 0.6m gate originally passed none, prior exploratory 1.0m screen retained 73.4s.',
        'candidates':['raw_TL8','raw_TL16','ellipsoid47','ellipsoid47_TL8','ellipsoid47_TL16'],
        'cv':'Five source47 20s test blocks with 15s guards. Ellipsoid re-fitted inside each fold. Ridge chosen by pooled held-out band RMSE; selected-method score remains internal tuning evidence, not an external accuracy estimate.',
        'ridge_grid':RIDGES,'processing':'Compute scalar magnitudes and static features at native pairs first. Resample scalar/features to40Hz, lowpass8Hz then20Hz. Derivatives from3Hz smoothed unit vectors. Fit0.1–0.9Hz band.',
        'selection':'Choose ellipsoid+TL only if its source47 CV band RMSE improves >=10% over ellipsoid alone; otherwise retain47-only ellipsoid. Direct raw-TL methods are cross-checks, not selected by Flight48.',
        'DC_convention':'TL corrections mean zero over47native fitting samples. Direct raw TL offset anchored to the47-only ellipsoid training mean. det(L47)=1, nominal gain convention, no independent absolute field.',
        '48_windows':'Retain138–140s passing low window and106–108s failed high candidate. Additional second-ascent candidate: amongcompletepowered20m+ windows starting>=140s, choose smallest maximum normalized original telemetry limit ratio. No magnetic selection.',
        'caveats':['Source field may vary with sensor position/height; building/terrain gradients may enter coefficients.',
            'Same vector sensor supplies features and target; approximation limits and common errors remain.',
            'Offline whole-record filtering has tails despite temporal guards. Full TL uses offline smoothed derivatives.',
            'No parameter bootstrap or independent absolute reference in this comparison. Native sample SD is not absolute accuracy.']}
    (ROOT/'PROTOCOL.json').write_text(json.dumps(protocol,indent=2))
    source=PREV/'results/flight_47_native.csv'
    d=pd.read_csv(source,usecols=['t','bx_ut','by_ut','bz_ut'])
    t=d.t.to_numpy();v=d[['bx_ut','by_ut','bz_ut']].to_numpy()
    assert np.isfinite(v).all() and np.diff(t).max()<.1
    runs=json.loads((PREV/'results/flight47_calibration_assessment.json').read_text())['fit_runs_s']
    native_train=runmask(t,runs);w,status=solve(v[native_train])
    yr,Xr=feature_native(t,v);ye,Xe=feature_native(t,transform(v,w))
    tt,_,_=grid(t,yr,Xr);train=runmask(tt,runs);assert train.sum()==1468
    folds=[]
    for group in np.unique(np.floor(tt[train]/20).astype(int)):
        lo,hi=group*20,(group+1)*20;te=train&(tt>=lo)&(tt<hi);tr=train&((tt<lo-15)|(tt>=hi+15))
        nt=native_train&((t<lo-15)|(t>=hi+15))
        if te.sum()>=100 and tr.sum()>=400:folds.append((int(group),tr,te,nt))
    assert len(folds)==5
    folded=[];records=[]
    for group,tr,te,nt in folds:
        fw,fs=solve(v[nt]);ey,eX=feature_native(t,transform(v,fw))
        _,rg,rx=grid(t,yr,Xr);_,eg,ex=grid(t,ey,eX)
        folded.append((group,tr,te,band(rg),band(rx),band(eg),band(ex)))
        records.append(dict(model='ellipsoid47',ridge=0,fold=group,n=int(te.sum()),rmse_nt=float(np.sqrt(np.mean(band(eg)[te]**2)))))
    CV=[];models={}
    baseline=np.sqrt(sum(r['n']*r['rmse_nt']**2 for r in records)/sum(r['n'] for r in records))
    CV.append(dict(model='ellipsoid47',ridge=0,cv_band_rmse_nt=float(baseline)))
    for kind,count in [('raw',8),('raw',16),('ellipsoid47',8),('ellipsoid47',16)]:
        name=f'{kind}_TL{count}';trials=[]
        for lam in RIDGES:
            sse=0.;total=0
            for group,tr,te,ry,rx,ey,ex in folded:
                y,X=(ry,rx) if kind=='raw' else (ey,ex)
                b=fit(X[tr,:count],y[tr],lam);err=y[te]-X[te,:count]@b;sse+=float(err@err);total+=len(err)
                records.append(dict(model=name,ridge=lam,fold=group,n=len(err),rmse_nt=float(np.sqrt(np.mean(err**2)))))
            trials.append((np.sqrt(sse/total),lam))
        score,lam=min(trials)
        y,X=(yr,Xr) if kind=='raw' else (ye,Xe)
        _,gy,gX=grid(t,y,X);b=fit(band(gX)[train,:count],band(gy)[train],lam)
        reference=X[native_train,:count].mean(axis=0)
        anchor=float((yr[native_train]-ye[native_train]).mean()) if kind=='raw' else 0.
        pred=y-(X[:,:count]-reference)@b-anchor
        np.testing.assert_allclose(pred[native_train].mean(),ye[native_train].mean(),atol=1e-7)
        models[name]=dict(kind=kind,terms=count,ridge=lam,coefficients=b.tolist(),reference_feature_mean=reference.tolist(),source47_anchor_nt=anchor,cv_band_rmse_nt=float(score))
        CV.append(dict(model=name,ridge=lam,cv_band_rmse_nt=float(score)))
    choices=[r for r in CV if r['model'].startswith('ellipsoid47_TL') and r['cv_band_rmse_nt']<=.9*baseline]
    selected=min(choices,key=lambda r:r['cv_band_rmse_nt'])['model'] if choices else 'ellipsoid47'
    frozen={'source_flight':47,'fit_only_47':True,'source_path':str(source),'source_sha256':hashlib.sha256(source.read_bytes()).hexdigest(),
        'fit_runs_s':runs,'native_fit_pairs':int(native_train.sum()),'fit_grid_samples':int(train.sum()),'fit_seconds':float(train.sum()/20),
        'ellipsoid_parameters':w.tolist(),'ellipsoid_matrix':matrix(w).tolist(),'ellipsoid_status':status,
        'source47_ellipsoid_training_mean_nt':float(ye[native_train].mean()),'models':models,'source_only_selected_method':selected,
        'gauge':'det(L47)=1 and source47-native mean-zero TL; direct raw TL anchored to47-only ellipsoid. Absolute field not validated.'}
    path=O/'frozen_47_only_models.json';path.write_text(json.dumps(frozen,indent=2))
    pd.DataFrame(CV).to_csv(O/'source47_cv.csv',index=False);pd.DataFrame(records).to_csv(O/'source47_cv_folds.csv',index=False)
    freeze={'sha256':hashlib.sha256(path.read_bytes()).hexdigest(),'source_only_selected_method':selected,'read_flight48':False,'read_flight38_parameters':False}
    (O/'freeze_record.json').write_text(json.dumps(freeze,indent=2))
    print(pd.DataFrame(CV).round(3).to_string(index=False),flush=True)
    print('FROZEN',json.dumps(freeze),flush=True)
if __name__=='__main__':main()
