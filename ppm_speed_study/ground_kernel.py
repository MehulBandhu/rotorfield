"""Ground velocity propagation; inherited magnetic likelihood. No wind state."""
import numpy as np
from numba import njit
from field_kernel import estimate,at_height,update
from stress_kernel import point
SIG0=.01/np.sqrt(2*1.25);SIGGM=.5*SIG0
@njit(cache=True)
def initialize(center,N,seed,mode):
 np.random.seed(seed);S=np.zeros((N,16));w=np.ones(N)/N
 for j in range(N):
  S[j,0]=center[0]+np.random.normal(0,.005);S[j,1]=center[1]+np.random.normal(0,.005)
  if mode==1:
   S[j,2]=np.random.normal(0,np.radians(2));S[j,3]=np.random.normal(0,np.radians(10)/3600);S[j,4]=np.random.normal(0,.02)
  else:
   bg=np.random.normal(0,SIGGM);sg=np.random.normal(0,SIGGM);S[j,2]=np.random.normal(0,SIG0)+bg;S[j,3]=bg;S[j,4]=np.random.normal(0,SIG0)+sg;S[j,5]=sg;S[j,7]=-sg
  S[j,9]=np.random.normal(0,5.);S[j,12]=10000.;S[j,14]=400.
 return S,w
@njit(cache=True)
def propagate(S,delta,dt,seed,mode):
 np.random.seed(seed);a=np.exp(-dt/600.);qh=5*np.sqrt(1-a*a);b=np.exp(-dt/1800.);qb=SIGGM*np.sqrt(1-b*b)
 for j in range(len(S)):
  if mode==1:S[j,2]+=S[j,3]*dt+np.random.normal(0,np.radians(.35)/60*np.sqrt(dt))
  else:
   nb=np.random.normal(0,qb);ns=np.random.normal(0,qb);S[j,2]+=(b-1)*S[j,3]+nb;S[j,3]=b*S[j,3]+nb;sg=S[j,5];S[j,4]+=(b-1)*sg+ns;S[j,5]=b*sg+ns;S[j,7]=-S[j,5]
  S[j,9]=a*S[j,9]+np.random.normal(0,qh);cs=np.cos(S[j,2]);sn=np.sin(S[j,2]);scale=max(.5,1+S[j,4]);dx=(delta[0]*cs-delta[1]*sn)/scale;dy=(delta[0]*sn+delta[1]*cs)/scale
  pos=.0003 if mode==1 else .00012
  S[j,0]+=dx+np.random.normal(0,pos*np.sqrt(dt));S[j,1]+=dy+np.random.normal(0,pos*np.sqrt(dt))
  af=np.exp(-np.hypot(dx,dy)/.12725501317634969);S[j,11]*=af;S[j,13]*=af;S[j,14]=af*af*S[j,14]+400*(1-af*af);S[j,12]+=dt/600.
@njit(cache=True)
def clean(S,mode):
 for j in range(len(S)):
  if mode==1:
   for k in range(5,9):S[j,k]=0.
  else:S[j,5]=-S[j,7];S[j,6]=0.;S[j,8]=0.
