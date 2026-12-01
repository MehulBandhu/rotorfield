"""Small meaningful tests for propagation, delayed updates and truth separation."""
import numpy as np
from continuous_kernel import navigate
z=np.zeros((160,160));f=np.ones_like(z);t=np.arange(6.)
delta=np.zeros((6,2));delta[1:,0]=.02;lag=np.zeros_like(delta);span=delta.copy();valid=np.zeros(6,dtype=np.bool_)
a=navigate(z,f,t,delta,lag,span,np.zeros(6),valid,np.ones(6),np.array([2.,2.,-.00001]),np.zeros(4),42,256)
assert np.max(abs(a[:,1]-(2+np.arange(6)*.02)))<1e-5
assert np.max(abs(a[:,2]-2))<1e-5
# No observations => no magnetic update, regardless of unused observation values.
b=navigate(z,f,t,delta,lag,span,np.full(6,1e9),valid,np.ones(6),np.array([2.,2.,-.00001]),np.zeros(4),42,256)
assert np.array_equal(a,b,equal_nan=True)
# Correct a deliberately rotated/scaled aided velocity, with known motion parameters.
# Deterministic propagation checked separately from stochastic parameter learning.
assert np.isfinite(a[:,:15]).all();assert (a[:,5]>0).all();assert (a[:,4]<=1+1e-12).all()
print('Continuous propagation, ignored unavailable observations, finite normalized diagnostics: passed')

from continuous_kernel import weighted_radius
rng=np.random.default_rng(7)
for n in [1,2,7,256,4096]:
 for trial in range(8):
  v=rng.uniform(size=n);w=rng.uniform(size=n);w/=w.sum();order=np.argsort(v);expected=v[order[np.searchsorted(np.cumsum(w[order]),.95)]]
  assert weighted_radius(v,w)==expected
assert weighted_radius(np.zeros(8),np.ones(8)/8)==0
print('Linear-time weighted radius agrees with sorting: passed')
from continuous_study import pack_dr
sch={'t':np.array([0.,1.5,3.5]),'avail':np.array([0.,2.5,4.5])};tg=np.arange(6.);x=tg.copy();y=tg*0
p=pack_dr(tg,x,y,sch,0);changed=x.copy();changed[3:]+=1000
p2=pack_dr(tg,changed,y,sch,0)
for v1,v2 in zip(p[0],p2[0]):assert np.array_equal(v1[:2],v2[:2])
assert p[0][2][1]==2.5
print('Past-only aided displacement: future samples cannot alter an available update: passed')
import pandas as pd
from replay_navigation_log import replay,causal_aiding
logs=pd.DataFrame({'time_s':np.arange(6.),'relative_e_m':np.arange(6.)*20,'relative_n_m':np.zeros(6)})
late=logs.copy();late.loc[3:,'relative_e_m']+=1e6
assert np.array_equal(causal_aiding(logs,np.array([2.5]),np.array([2.5])),causal_aiding(late,np.array([2.5]),np.array([2.5])))
m=pd.DataFrame({'available_s':[1.,2.],'record_start_s':[.2,1.2],'record_end_s':[.8,1.8],'field_nt':[0.,0.],'valid':[0,0]})
p={'easting_m':609200.,'northing_m':1522325.,'sigma_m':.01}
f=replay(m,logs,p,N=256,data={'z':z,'fmap':np.ones_like(z)})
assert abs(f.easting_m.iloc[-1]-609240)<1.
assert 'error_m' not in f
try:replay(m.assign(record_end_s=[2.,3.]),logs,p,N=16,data={'z':z,'fmap':np.ones_like(z)})
except ValueError:pass
else:raise AssertionError('Future recording accepted')
print('Measured-log adapter, input rejection and evaluation-only truth separation: passed')
