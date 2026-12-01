import numpy as np
from field_kernel import initialize,propagate,estimate,at_height
S,w=initialize(np.array([2.,2.]),np.zeros(2),2048,7,np.radians(10)/3600)
S[:,2:10]=0;S[:,0]=2;S[:,1]=2
propagate(S,np.array([.02,0.]),1,99);m,*_=estimate(S,w)
assert abs(m[0]-2.02)<.00015 and abs(m[1]-2)<.00015
z=np.full((100,100),100.);z20=z-20;z40=z-40
assert at_height(z,z20,z40,1,1,10)==90
assert at_height(z,z20,z40,1,1,30)==70
# The supported upper-half interpolation must not extrapolate below the survey.
assert np.isnan(at_height(z,z20,z40,1,1,-10))
print('Wind/airspeed propagation and height interpolation passed')
from field_operation import window_quadrature
for ci in range(4):
 nodes,weights=window_quadrature(ci)
 assert np.all(weights>0) and abs(weights.sum()-1)<1e-10
 assert np.all(abs(nodes)<[1.,1.1,.55,.275][ci]/2)
print('All recording-response quadrature nodes lie inside the past recording interval')

# A physically out-of-band tone must not reappear as a good aliased reading.
from types import SimpleNamespace
import field_operation as op
n=11;hist={'field':np.full(n,op.wf.FS/op.wf.GAMMA),'rotation':np.zeros(n),'amplitude':np.ones(n)}
ctx={'mid':0,'speed':25,'profile':'reference','clock':0}
cal=SimpleNamespace(extra_frequency_jitter_nt=0.,noise_complex_rms=1e-4)
_,good,_=op.waveform(ctx,0,0,np.arange(n),hist,cal,0.)
assert not good
hist['field'][:]=100.
value,good,_=op.waveform(ctx,0,0,np.arange(n),hist,cal,0.)
assert good and abs(value-100)<.01
print('Out-of-band alias rejection and in-band recovery passed')
