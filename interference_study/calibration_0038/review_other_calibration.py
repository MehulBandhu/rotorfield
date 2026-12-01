"""Reproduce the supplied calibration method and audit scoring/scale conventions."""
from pathlib import Path
import json
import numpy as np
import pandas as pd
from scipy.optimize import least_squares
from analyze import ROOT,OUT,apply,ellipse

DEST=OUT/'other_method_review'

def matrix(p,kind):
    if kind=='sphere':return np.eye(3)
    if kind=='scales':return np.diag([1.,p[4],p[5]])
    return np.array([[1.,p[6],p[7]],[p[6],p[4],p[8]],[p[7],p[8],p[5]]])

def size(p,kind,v):return np.linalg.norm((v-p[:3])@matrix(p,kind).T,axis=1)

def main():
    DEST.mkdir(exist_ok=True)
    a=pd.read_csv(ROOT/'input/flight_0038/mag_aligned.csv');t=a.t.to_numpy()
    b=a[['bx_ut','by_ut','bz_ut']].to_numpy()*1000
    gyro=np.degrees(np.sqrt(a.p**2+a.q**2+a.r**2)).interpolate().bfill().to_numpy()
    use=(t>=2)&(t<124.5)&(gyro<60);turn=use&(t<66);tilt=use&(t>=66)
    initial={'sphere':[14000,8000,10000,41000],'scales':[14000,8000,10000,41000,1,1],'full':[14000,8000,10000,41000,1,1,0,0,0]}
    def fit(kind,mask):
        ix=np.flatnonzero(mask)[::2]
        result=least_squares(lambda p:size(p,kind,b[ix])-p[3],initial[kind],x_scale=np.r_[1e3,1e3,1e3,1e3,[.05]*(len(initial[kind])-4)])
        return result,ix
    fits={};fitting={}
    for kind in initial:
        result,ix=fit(kind,use);fits[kind]=result.x;v=size(result.x,kind,b[use])
        fitting[kind]={'parameters':result.x.tolist(),'matrix':matrix(result.x,kind).tolist(),'success':result.success,'nfev':result.nfev,'std_nt':float(v.std()),'mean_nt':float(v.mean()),'sphere_radius_parameter_nt':float(result.x[3]),'turn_std_nt':float(size(result.x,kind,b[turn]).std()),'tilt_std_nt':float(size(result.x,kind,b[tilt]).std()),'fit_pairs_sharing_a_raw_measurement':int(np.sum(np.diff(ix)==1)),'matrix_eigenvalues':np.linalg.eigvalsh(matrix(result.x,kind)).tolist()}
    blocks=(t//10).astype(int)%2==0
    tests=[('even10s_to_odd10s',use&blocks,use&~blocks),('odd10s_to_even10s',use&~blocks,use&blocks),('turn_to_tilt',turn,tilt),('tilt_to_turn',tilt,turn),('early_turn_to_late_turn',turn&(t<33),turn&(t>=33)),('first95s_to_rest',use&(t<95),use&(t>=95))]
    rows=[]
    for name,tr,te in tests:
        for kind in initial:
            result,ix=fit(kind,tr);pred=size(result.x,kind,b[te]);err=pred-result.x[3]
            testix=np.flatnonzero(te)
            overlap=np.intersect1d(np.r_[ix,ix+1],np.r_[testix,testix+1])
            rows.append(dict(test=name,model=kind,optimizer_success=result.success,nfev=result.nfev,heldout_std_nt=pred.std(),heldout_mean_nt=pred.mean(),training_radius_nt=result.x[3],heldout_bias_to_training_radius_nt=err.mean(),heldout_rmse_to_training_radius_nt=np.sqrt(np.mean(err**2)),shared_raw_measurements_between_train_and_test=len(overlap)))
    cv=pd.DataFrame(rows);cv.to_csv(DEST/'reproduced_validation.csv',index=False)
    other=fits['full'];m=matrix(other,'full');factor=float(np.linalg.det(m)**(-1/3));own=json.loads((OUT/'models.json').read_text())['ellipsoid'];ownw=np.array(own['parameters']);ownL=np.array(own['matrix'])
    transfer=[]
    for n in [37,39]:
        d=pd.read_csv(OUT/f'flight_{n}_disjoint_pairs.csv');v=d[['bx_ut','by_ut','bz_ut']].to_numpy()
        mask=(d.t>=20)&(d.t<330)&(d.ina_a>12)&(d.armed>.99) if n==37 else (d.t>=5)&(d.t<33)&(d.ina_a>12)&(d.armed>.99)
        y=size(other,'full',v[mask]*1000);ours=apply(v[mask],ownw,'ellipsoid')*1000
        transfer.append(dict(flight=n,other_original_gauge_mean_nt=y.mean(),other_original_gauge_std_nt=y.std(),other_det1_gauge_mean_nt=(y*factor).mean(),other_det1_gauge_std_nt=(y*factor).std(),our_det1_gauge_mean_nt=ours.mean(),our_det1_gauge_std_nt=ours.std()))
    pd.DataFrame(transfer).to_csv(DEST/'heldout_flights_comparison.csv',index=False)
    selected=pd.read_csv(OUT/'high_hover_evidence/all_256_samples.csv');v=selected[['bx_ut','by_ut','bz_ut']].to_numpy()*1000
    q=size(other,'full',v)
    matched,condition=ellipse(b[np.flatnonzero(use)[::2]]/1000)
    matched_high=apply(v/1000,matched,'ellipsoid')*1000
    assert np.allclose(q*factor,np.linalg.norm((v-other[:3])@(factor*m).T,axis=1))
    assert abs(other[3]-40796.7)<.1 and abs(fitting['full']['std_nt']-66.4)<.1
    report={'used_rows':int(use.sum()),'fit_rows':len(np.flatnonzero(use)[::2]),'rate_cut_rows_removed':int(((t>=2)&(t<124.5)&~(gyro<60)).sum()),
            'fits':fitting,'scale_factor_to_determinant_one':factor,'other_radius_det1_nt':float(other[3]*factor),'our_radius_det1_nt':float(np.exp(ownw[8])*1000),
            'normalized_metric_relative_difference':float(np.linalg.norm((factor*m).T@(factor*m)-ownL.T@ownL)/np.linalg.norm(ownL.T@ownL)),
            'highest_hover_other_original_gauge_mean_nt':float(q.mean()),'highest_hover_other_det1_gauge_mean_nt':float((q*factor).mean()),'highest_hover_our_mean_nt':float(selected.corrected_nt.mean()),
            'matched_interval_our_det1_model':{'parameters':matched.tolist(),'condition':condition,'radius_nt':float(np.exp(matched[8])*1000),'scatter_nt':float(apply(b[np.flatnonzero(use)[::2]]/1000,matched,'ellipsoid').std()*1000),'highest_hover_mean_nt':float(matched_high.mean()),'note':'Same raw rows and mask, no filtering. Constraints on gain produce slightly different least-squares optima.'},
            'judgment':'Sound static ellipsoid calibration; validation scatter must be supplemented by held-out bias/RMSE and flight transfer; no independent absolute-field anchor',
            'limitations':['Symmetric matrix unconstrained in supplied method; reproduced full solution is positive definite','Twenty-start claim not independently repeated','Mask-then-stride can share a few raw measurements at gaps; quantify rather than assume independence','Full-band OLS is reasonable under stationary constant-field errors; no robust loss is not itself a defect','No absolute known field; M00=1 and det(M)=1 are different gain gauges','Do not substitute these parameters into TL features; this is a static ellipsoid model']}
    (DEST/'review.json').write_text(json.dumps(report,indent=2))
    print(json.dumps(report,indent=2));print(cv.round(2).to_string(index=False));print(pd.DataFrame(transfer).round(2).to_string(index=False))

if __name__=='__main__':main()
