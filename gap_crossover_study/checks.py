"""Independent algebra, missing-map invariants, and geography leakage checks."""
import json,time
import numpy as np
from scipy.special import softmax,logsumexp
from design import R,split
from kernel import mixture,filt

def main():
 checks={};rng=np.random.default_rng(19)
 for _ in range(1000):
  A=rng.normal(size=(3,3));P=A@A.T;H=rng.normal(size=3);err=rng.normal()*100;v=.01+H@P@H;ph=P@H;vs=np.array([v,v+250**2]);l=np.log([.98,.02])-.5*(np.log(vs)+err**2/vs);p=softmax(l);means=np.array([ph*err/q for q in vs]);mu=p@means;cov=sum(p[j]*(P-np.outer(ph,ph)/vs[j]+np.outer(means[j]-mu,means[j]-mu)) for j in range(2));ll,pi,inv,adjust=mixture(v,err)
  assert np.allclose(ll,logsumexp(l));assert np.allclose(ph*err*inv,mu);assert np.allclose(P-np.outer(ph,ph)*adjust,cov);assert np.linalg.eigvalsh(cov).min()>-1e-8
 checks['robust_update_vs_exact_two_component_posterior']=1000
 z=np.arange(128)[None,:]*2+np.arange(128)[:,None];sigma=np.zeros_like(z);mask=np.zeros_like(z,dtype=bool);t=np.arange(41.);d=np.tile([.025,0],(41,1));d[0]=0;lags=np.zeros((41,3,2));obs=150+np.arange(41)*.25;prior=np.array([10.,10.]);args=[z,sigma,mask,.5,t,d,lags,obs,prior,1234,512]
 full=filt(*args,1);part=filt(*args,2);skip=filt(*args,3);assert np.array_equal(full,part);assert np.array_equal(full,skip);checks['all_known_partial_equals_full']=True
 args[2]=np.ones_like(mask);empty=filt(*args,2);dr=filt(*args,0);assert np.array_equal(empty[:,:6],dr[:,:6]);checks['all_missing_equals_dead_reckoning']=True
 assert np.isfinite(full).all();assert np.array_equal(full,filt(*args[:2],mask,*args[3:],1));checks['repeatability_and_finite']=True
 nav=np.load(R/'data/navigation_windows.npz');raw=split.load();old=raw['region'];train=np.load(R/'data/train.npz')['region_train'];assert not np.any(train&nav['cal_region']);assert not np.any(train&nav['test_region']);assert not np.any(nav['cal_region']&nav['test_region'])
 for name in ['cal','test']:
  for i,j in nav[name+'_corners']:assert np.all(old[i:i+128,j:j+128]==split.TEST)
 checks['both_calibration_and_final_test_unseen_by_legacy_optimizer']=True;checks['new_training_calibration_test_disjoint']=True
 checks['calibration_test_min_edge_buffer_km']=(np.nonzero(nav['test_region'])[1].min()-np.nonzero(nav['cal_region'])[1].max()-1)*.2
 assert checks['calibration_test_min_edge_buffer_km']>=10
 (R/'validation/checks.json').write_text(json.dumps(checks,indent=2));print(checks,flush=True)
if __name__=='__main__':main()
