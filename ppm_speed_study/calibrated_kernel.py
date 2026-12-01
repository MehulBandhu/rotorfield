"""Calibration-prior companion; inherited likelihood and estimate, no truth inputs."""
import numpy as np
from numba import njit
from stress_kernel import point
from continuous_kernel import weighted_radius
# E,N,heading,gyro drift,scale,wind E/N,slow wind E/N,height bias,offset,spatial,Pcc,Pcu,Puu,logweight
@njit(cache=True)
def initialize(center,wind,N,seed,gyro_sd,air0,v):
 np.random.seed(seed);S=np.zeros((N,16));w=np.ones(N)/N
 for j in range(N):
  S[j,0]=center[0]+np.random.normal(0,.005);S[j,1]=center[1]+np.random.normal(0,.005)
  S[j,2]=np.random.normal(0,np.radians(2)*v[0]);S[j,3]=np.random.normal(0,gyro_sd*v[1]);S[j,4]=np.random.normal(0,.02*v[2])
  S[j,7]=np.random.normal(0,.001*v[3]);S[j,8]=np.random.normal(0,.001*v[3])
  extraE=0.;extraN=0.
  if air0 is not None:
   cb=np.cos(S[j,2]);sb=np.sin(S[j,2]);sc=1+S[j,4]
   extraE=air0[0]-(air0[0]*cb-air0[1]*sb)/sc;extraN=air0[1]-(air0[0]*sb+air0[1]*cb)/sc
  S[j,5]=wind[0]+extraE-S[j,7]+np.random.normal(0,.0015133 if v[7]==1 else np.sqrt((.0015*v[7])**2+.0002**2));S[j,6]=wind[1]+extraN-S[j,8]+np.random.normal(0,.0015133 if v[7]==1 else np.sqrt((.0015*v[7])**2+.0002**2))
  S[j,9]=np.random.normal(0,5.*v[4]);S[j,12]=10000.;S[j,14]=400.*v[5]**2
 return S,w

@njit(cache=True)
def propagate(S,air,dt,seed,v):
 np.random.seed(seed);a=np.exp(-dt/600.);qw=.001*v[3]*np.sqrt(1-a*a);qh=5*v[4]*np.sqrt(1-a*a)
 for j in range(len(S)):
  S[j,2]+=S[j,3]*dt+np.random.normal(0,np.radians(.35)/60*np.sqrt(dt))
  S[j,7]=a*S[j,7]+np.random.normal(0,qw);S[j,8]=a*S[j,8]+np.random.normal(0,qw);S[j,9]=a*S[j,9]+np.random.normal(0,qh)
  cs=np.cos(S[j,2]);sn=np.sin(S[j,2]);scale=max(.5,1+S[j,4]);dx=(air[0]*cs-air[1]*sn)/scale+(S[j,5]+S[j,7])*dt;dy=(air[0]*sn+air[1]*cs)/scale+(S[j,6]+S[j,8])*dt
  S[j,0]+=dx+np.random.normal(0,.0005*np.sqrt(10*dt));S[j,1]+=dy+np.random.normal(0,.0005*np.sqrt(10*dt))
  af=np.exp(-np.hypot(dx,dy)/.12725501317634969);S[j,11]*=af;S[j,13]*=af;S[j,14]=af*af*S[j,14]+400*v[5]**2*(1-af*af);S[j,12]+=dt/600.*v[6]**2

from field_kernel import at_height,update,estimate
