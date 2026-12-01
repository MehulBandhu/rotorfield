"""Acceptance invariants before evaluating new navigation test outcomes."""
import json,hashlib
import numpy as np
from scipy.ndimage import distance_transform_edt
from settings import R,CASES,hidden
from kernel import filt,point
from mp.windows import normalise
W=np.load(R/'data/windows.npz');train=W['train_region'];checks={}
for region in ['cal','validation','test']:
 for i,j in W[region+'_corners']:assert not train[i:i+128,j:j+128].any()
checks['training_calibration_validation_test_disjoint']=True
checks['minimum_test_to_training_distance_km']=float(np.min(distance_transform_edt(~train)[W['test_region']])*.2);assert checks['minimum_test_to_training_distance_km']>=10
for region in ['cal','validation','test']:
 for z,native in zip(W[region],W[region+'_native']):
  for i,j in [(0,0),(20,70),(100,100),(127,127)]:assert abs(point(native,j*.2+.05,i*.2+.05,.1)-z[i,j])<.001
checks['native_truth_and_survey_point_coordinates_agree']=True
z=W['cal'][0].copy();h=hidden(CASES[20],phase=(.2,.8));z2=z.copy();z2[h]+=10000;observed=np.where(~h,z,np.nan);observed2=np.where(~h,z2,np.nan);v,mu,a=normalise(observed,~h);v2,mu2,a2=normalise(observed2,~h);assert np.array_equal(v,v2) and np.array_equal(mu,mu2) and a==a2;checks['hidden_truth_cannot_change_predictor_input_or_normalization']=True
N=512;t=np.arange(81.);delta=np.tile([.025,0],(81,1));delta[0]=0;lag=np.zeros((81,3,2));prior=np.array([10.,10.]);obs=150+np.sin(t)*20;field=np.full((128,128),170.);sigma=np.exp(np.linspace(0,6,128))[None,:]*np.ones((128,1));mask=np.zeros((128,128),bool);length=np.array([.127255,.4,2.])
a=filt(field,sigma,mask,length,.3,t,delta,lag,obs,prior,1234,N,1,20.,1);b=filt(field,sigma,mask,length,.3,t,delta,lag,obs,prior,1234,N,0,20.,1);assert np.allclose(a[:,:3],b[:,:3],rtol=1e-7,atol=1e-9);checks['flat_reference_has_no_localization_from_uncertainty_pattern']=True
field=np.arange(128)[None,:]*3+np.arange(128)[:,None]*2.;sigma=np.full((128,128),35.);a=filt(field,sigma,mask,length,.3,t,delta,lag,obs,prior,1234,N,1,20.,1);b=filt(field,sigma,mask,length,.3,t,delta,lag,obs,prior,1234,N,1,20.,0);assert np.allclose(a[:,:3],b[:,:3],rtol=1e-7,atol=1e-9);checks['uniform_covariance_reproduces_position_dependent_filter']=True
sigma[:]=0;a=filt(field,sigma,mask,length,.3,t,delta,lag,obs,prior,1234,N,1,20.,1);b=filt(field,sigma,mask,length,.3,t,delta,lag,obs,prior,1234,N,2,20.,1);assert np.array_equal(a,b);checks['all_known_empty_equals_full']=True
mask[:]=True;a=filt(field,sigma,mask,length,.3,t,delta,lag,obs,prior,1234,N,2,20.,1);b=filt(field,sigma,mask,length,.3,t,delta,lag,obs,prior,1234,N,0,20.,1);assert np.array_equal(a[:,:6],b[:,:6]);checks['all_missing_equals_dead_reckoning']=True
sigma[:]=1e8;mask[:]=False;a=filt(field,sigma,mask,length,.3,t,delta,lag,obs,prior,1234,N,1,20.,1);b=filt(field,sigma,mask,length,.3,t,delta,lag,obs,prior,1234,N,0,20.,1);assert np.max(abs(a[:,:2]-b[:,:2]))<1e-5;checks['uninformative_map_limit_approaches_dead_reckoning']=True
mask[:]=False;mask[:,51:60]=True;z1=field.copy();z2=field.copy();z1[mask]=np.nan;z2[mask]=1e9;sigma[:]=0;a=filt(z1,sigma,mask,length,.3,t,delta,lag,obs,prior,1234,N,2,20.,1);b=filt(z2,sigma,mask,length,.3,t,delta,lag,obs,prior,1234,N,2,20.,1);assert np.array_equal(a,b);checks['empty_baseline_never_uses_hidden_node_values']=True
(R/'validation/checks.json').write_text(json.dumps(checks,indent=2));print(checks,flush=True)
