"""Online magnetic/airspeed/heading/wind filter; no truth inputs."""
import numpy as np
from numba import njit
from stress_kernel import point
from continuous_kernel import weighted_radius
# E,N,heading,gyro drift,scale,wind E/N,slow wind E/N,height bias,offset,spatial,Pcc,Pcu,Puu,logweight
@njit(cache=True)
def initialize(center,wind,N,seed,gyro_sd,air0=None):
 np.random.seed(seed);S=np.zeros((N,16));w=np.ones(N)/N
 for j in range(N):
  S[j,0]=center[0]+np.random.normal(0,.005);S[j,1]=center[1]+np.random.normal(0,.005)
  S[j,2]=np.random.normal(0,np.radians(2));S[j,3]=np.random.normal(0,gyro_sd);S[j,4]=np.random.normal(0,.02)
  S[j,7]=np.random.normal(0,.001);S[j,8]=np.random.normal(0,.001)
  extraE=0.;extraN=0.
  if air0 is not None:
   cb=np.cos(S[j,2]);sb=np.sin(S[j,2]);sc=1+S[j,4]
   extraE=air0[0]-(air0[0]*cb-air0[1]*sb)/sc;extraN=air0[1]-(air0[0]*sb+air0[1]*cb)/sc
  S[j,5]=wind[0]+extraE-S[j,7]+np.random.normal(0,.0015133);S[j,6]=wind[1]+extraN-S[j,8]+np.random.normal(0,.0015133)
  S[j,9]=np.random.normal(0,5.);S[j,12]=10000.;S[j,14]=400.
 return S,w

@njit(cache=True)
def propagate(S,air,dt,seed):
 np.random.seed(seed);a=np.exp(-dt/600.);qw=.001*np.sqrt(1-a*a);qh=5*np.sqrt(1-a*a)
 for j in range(len(S)):
  S[j,2]+=S[j,3]*dt+np.random.normal(0,np.radians(.35)/60*np.sqrt(dt))
  S[j,7]=a*S[j,7]+np.random.normal(0,qw);S[j,8]=a*S[j,8]+np.random.normal(0,qw);S[j,9]=a*S[j,9]+np.random.normal(0,qh)
  cs=np.cos(S[j,2]);sn=np.sin(S[j,2]);scale=max(.5,1+S[j,4]);dx=(air[0]*cs-air[1]*sn)/scale+(S[j,5]+S[j,7])*dt;dy=(air[0]*sn+air[1]*cs)/scale+(S[j,6]+S[j,8])*dt
  S[j,0]+=dx+np.random.normal(0,.0005*np.sqrt(10*dt));S[j,1]+=dy+np.random.normal(0,.0005*np.sqrt(10*dt))
  af=np.exp(-np.hypot(dx,dy)/.12725501317634969);S[j,11]*=af;S[j,13]*=af;S[j,14]=af*af*S[j,14]+400*(1-af*af);S[j,12]+=dt/600.

@njit(cache=True)
def at_height(z0,z20,z40,x,y,h):
 if h<0 or h>40:return np.nan
 if h<=20:return point(z0,x,y)*(1-h/20)+point(z20,x,y)*(h/20)
 return point(z20,x,y)*(2-h/20)+point(z40,x,y)*(h/20-1)

@njit(cache=True)
def update(S,w,z0,z20,z40,fmap,obs,white,lags,heights,quad,seed):
 # lags[q] = measured air displacement and time from recording quadrature point to availability.
 nis=0.;prob_in=0.;N=len(S)
 for j in range(N):
  cs=np.cos(S[j,2]);sn=np.sin(S[j,2]);scale=max(.5,1+S[j,4]);pred=0.;mx=0.;my=0.
  for q in range(3):
   x=S[j,0]-(lags[q,0]*cs-lags[q,1]*sn)/scale-(S[j,5]+S[j,7])*lags[q,2]
   y=S[j,1]-(lags[q,0]*sn+lags[q,1]*cs)/scale-(S[j,6]+S[j,8])*lags[q,2]
   pred+=quad[q]*at_height(z0,z20,z40,x,y,heights[q]-S[j,9]);mx+=quad[q]*x;my+=quad[q]*y
  g=point(fmap,mx,my)
  if not np.isfinite(pred) or not np.isfinite(g):S[j,15]=-1e100;continue
  e=obs-pred-S[j,10]-g*S[j,11];hc=S[j,12]+g*S[j,13];hu=S[j,13]+g*S[j,14];v0=max(1e-8,hc+g*hu+white**2);v1=v0+250**2
  l0=np.log(.98)-.5*(np.log(v0)+e*e/v0);l1=np.log(.02)-.5*(np.log(v1)+e*e/v1);high=max(l0,l1);pi=np.exp(l0-high)/(np.exp(l0-high)+np.exp(l1-high));S[j,15]+=high+np.log(np.exp(l0-high)+np.exp(l1-high))
  inv=pi/v0+(1-pi)/v1;extra=e*e*(pi/v0**2+(1-pi)/v1**2-inv**2);S[j,10]+=hc*e*inv;S[j,11]+=hu*e*inv
  S[j,12]=max(1e-9,S[j,12]-hc*hc*inv+hc*hc*extra);S[j,13]-=hc*hu*inv-hc*hu*extra;S[j,14]=max(1e-9,S[j,14]-hu*hu*inv+hu*hu*extra)
  nis+=w[j]*e*e/v0;prob_in+=w[j]*pi
 high=np.max(S[:,15])
 if high<-1e90:return S,w,np.nan,np.nan,False
 w=np.exp(S[:,15]-high);w/=w.sum();ess=1/np.sum(w*w)
 if ess<N/2:
  np.random.seed(seed);cc=np.cumsum(w);cc[-1]=1.;u=np.random.random()/N;idx=np.zeros(N,np.int64);j=0
  for k in range(N):
   while cc[j]<u+k/N:j+=1
   idx[k]=j
  S=S[idx].copy()
  for j in range(N):
   S[j,0]+=np.random.normal(0,.001);S[j,1]+=np.random.normal(0,.001)
   S[j,5]+=np.random.normal(0,.0001);S[j,6]+=np.random.normal(0,.0001)
   S[j,2]+=np.random.normal(0,np.radians(.006));S[j,4]+=np.random.normal(0,.0001);S[j,15]=0.
  w=np.ones(N)/N
 return S,w,nis,prob_in,True

@njit(cache=True)
def estimate(S,w):
 m=np.zeros(10)
 for j in range(len(S)):
  for k in range(10):m[k]+=S[j,k]*w[j]
 rr=np.sqrt((S[:,0]-m[0])**2+(S[:,1]-m[1])**2);r95=weighted_radius(rr,w);p200=np.sum(w*(rr<=.2));ess=1/np.sum(w*w)
 c=np.sum(w*np.cos(S[:,2])/(1+S[:,4]));s=np.sum(w*np.sin(S[:,2])/(1+S[:,4]))
 return m,r95,p200,ess,c,s
