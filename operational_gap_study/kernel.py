"""Gaussian particle filter with a shared prior-region map-error covariance.
Map uncertainty is averaged over the predicted pose cloud before matching.
This deliberately prevents the uncertainty envelope itself from becoming a landmark.
It is a Gaussian approximation, not the exact posterior of a spatially varying GP.
"""
import numpy as np
from numba import njit
@njit(cache=True)
def point(z,x,y,dx=.2):
 j=int(np.floor(x/dx));i=int(np.floor(y/dx))
 if i<0 or j<0 or i>=z.shape[0]-1 or j>=z.shape[1]-1:return np.nan
 a=x/dx-j;b=y/dx-i
 return (1-b)*((1-a)*z[i,j]+a*z[i,j+1])+b*((1-a)*z[i+1,j]+a*z[i+1,j+1])
@njit(cache=True)
def known(mask,x,y,dx=.2):
 j=int(np.floor(x/dx+.5));i=int(np.floor(y/dx+.5));return 0<=i<mask.shape[0] and 0<=j<mask.shape[1] and not mask[i,j]
@njit(cache=True)
def observed_point(z,mask,x,y,dx=.2):
 """Renormalized bilinear interpolation of surveyed nodes only; hidden values never enter."""
 j=int(np.floor(x/dx));i=int(np.floor(y/dx))
 if i<0 or j<0 or i>=z.shape[0]-1 or j>=z.shape[1]-1:return np.nan
 if not (mask[i,j] or mask[i+1,j] or mask[i,j+1] or mask[i+1,j+1]):return point(z,x,y,dx)
 a=x/dx-j;b=y/dx-i;value=0.;mass=0.
 for di in range(2):
  for dj in range(2):
   if not mask[i+di,j+dj]:
    wt=(b if di else 1-b)*(a if dj else 1-a);value+=wt*z[i+di,j+dj];mass+=wt
 return value/mass if mass>0 else np.nan
@njit(cache=True)
def r95(rr,w):
 a=rr.copy();b=w.copy();lo=0;hi=len(a)-1;target=.95
 while lo<hi:
  pivot=a[(lo+hi)//2];i=lo;j=lo;k=hi;less=0.;equal=0.
  while j<=k:
   if a[j]<pivot:
    v=a[i];a[i]=a[j];a[j]=v;v=b[i];b[i]=b[j];b[j]=v;less+=b[i];i+=1;j+=1
   elif a[j]>pivot:
    v=a[k];a[k]=a[j];a[j]=v;v=b[k];b[k]=b[j];b[j]=v;k-=1
   else:equal+=b[j];j+=1
  if target<=less:hi=i-1
  elif target<=less+equal:return pivot
  else:target-=less+equal;lo=k+1
 return a[lo]
@njit(cache=True)
def filt(z,sigma,hidden,lengths,mix,t,delta,lags,obs,prior,seed,N,mode,base_sigma=20.,shared=1):
 """mode 0 DR, 1 filled, 2 partial-empty, 3 skip-empty. shared=0 is the diagnostic position-dependent covariance control."""
 np.random.seed(seed);n=len(t);x=prior[0]+np.random.normal(0,.005,N);y=prior[1]+np.random.normal(0,.005,N);b=np.random.normal(0,np.radians(2),N);bg=np.random.normal(0,np.radians(1),N);sc=np.random.normal(0,.02,N);w=np.ones(N)/N;lw=np.zeros(N);m=np.zeros((N,3));P=np.zeros((N,3,3))
 for j in range(N):
  for c in range(3):P[j,c,c]=1.
 out=np.zeros((n,11));pred=np.empty(N);ss=np.empty(N);ll=np.empty(N);used=0;h1=np.sqrt(mix);h2=np.sqrt(1-mix)
 for k in range(n):
  if k:
   dd=np.hypot(delta[k,0],delta[k,1]);a=np.exp(-1/300);f=np.exp(-dd/lengths)
   for j in range(N):
    bg[j]=a*bg[j]+np.random.normal(0,np.radians(1)*np.sqrt(1-a*a));c=np.cos(b[j]+bg[j]);s=np.sin(b[j]+bg[j]);q=max(.5,1+sc[j]);x[j]+=(delta[k,0]*c-delta[k,1]*s)/q+np.random.normal(0,.0003);y[j]+=(delta[k,0]*s+delta[k,1]*c)/q+np.random.normal(0,.0003)
    for u in range(3):
     m[j,u]*=f[u]
     for v in range(3):P[j,u,v]*=f[u]*f[v]
     P[j,u,u]+=1-f[u]*f[u]
  supported=mode>0 and k>0;mass=0.;observed_mass=0.;mean_sig=0.
  if supported:
   for j in range(N):
    c=np.cos(b[j]+bg[j]);s=np.sin(b[j]+bg[j]);q=max(.5,1+sc[j]);p=0.;sig=0.;ok=True;surveyed=True
    for h in range(3):
     xx=x[j]-(lags[k,h,0]*c-lags[k,h,1]*s)/q;yy=y[j]-(lags[k,h,0]*s+lags[k,h,1]*c)/q;wt=8/18 if h==1 else 5/18
     kk=known(hidden,xx,yy)
     if not kk:surveyed=False
     if mode>=2 and not kk:ok=False
     p+=wt*(observed_point(z,hidden,xx,yy) if mode>=2 else point(z,xx,yy));sig+=wt*point(sigma,xx,yy)
    pred[j]=p if ok else np.nan;ss[j]=sig
    if ok and np.isfinite(p) and np.isfinite(sig):mass+=w[j];mean_sig+=w[j]*sig*sig
    if surveyed:observed_mass+=w[j]
   supported=mass>=(.99 if mode==3 else .01)
  if supported:
   ll[:]=np.nan;common_sigma=np.sqrt(mean_sig/mass)
   for j in range(N):
    if not np.isfinite(pred[j]) or not np.isfinite(ss[j]):continue
    sig=common_sigma if shared else ss[j];H0=base_sigma;H1=sig*h1;H2=sig*h2
    ph0=P[j,0,0]*H0+P[j,0,1]*H1+P[j,0,2]*H2;ph1=P[j,1,0]*H0+P[j,1,1]*H1+P[j,1,2]*H2;ph2=P[j,2,0]*H0+P[j,2,1]*H1+P[j,2,2]*H2;v=.01+H0*ph0+H1*ph1+H2*ph2;err=obs[k]-pred[j]-H0*m[j,0]-H1*m[j,1]-H2*m[j,2];ll[j]=-.5*(np.log(v)+err*err/v)
    m[j,0]+=ph0*err/v;m[j,1]+=ph1*err/v;m[j,2]+=ph2*err/v
    P[j,0,0]-=ph0*ph0/v;P[j,0,1]-=ph0*ph1/v;P[j,0,2]-=ph0*ph2/v;P[j,1,1]-=ph1*ph1/v;P[j,1,2]-=ph1*ph2/v;P[j,2,2]-=ph2*ph2/v;P[j,1,0]=P[j,0,1];P[j,2,0]=P[j,0,2];P[j,2,1]=P[j,1,2]
   hi=np.nanmax(ll);den=0.;goodmass=0.
   for j in range(N):
    if np.isfinite(ll[j]):den+=w[j]*np.exp(ll[j]-hi);goodmass+=w[j]
   neutral=hi+np.log(den/goodmass)
   for j in range(N):lw[j]+=ll[j] if np.isfinite(ll[j]) else neutral
   w=np.exp(lw-np.max(lw));w/=w.sum();used+=1
  mx=w@x;my=w@y;rr=np.hypot(x-mx,y-my);rad=r95(rr,w);ess=1/np.sum(w*w);out[k]=[mx,my,rad,ess,used,int(supported),observed_mass,np.sqrt(mean_sig/mass) if mass>0 else 0.,np.sum(w*(rr<=.05)),np.sum(w*(rr<=.1)),np.sum(w*(rr<=.2))]
  if supported and ess<N/2:
   cc=np.cumsum(w);cc[-1]=1.;idx=np.searchsorted(cc,(np.random.random()+np.arange(N))/N);x=x[idx];y=y[idx];b=b[idx];bg=bg[idx];sc=sc[idx];m=m[idx];P=P[idx]
   for j in range(N):x[j]+=np.random.normal(0,.001);y[j]+=np.random.normal(0,.001);b[j]+=np.random.normal(0,.0001);sc[j]+=np.random.normal(0,.0001)
   w[:]=1/N;lw[:]=0.
 return out
