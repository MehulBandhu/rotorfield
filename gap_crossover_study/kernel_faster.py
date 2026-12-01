import numpy as np
from numba import njit
from quantile_check import weighted95
@njit(cache=True)
def point(z,x,y):
 j=int(np.floor(x/.2));i=int(np.floor(y/.2))
 if i<0 or j<0 or i>=127 or j>=127:return np.nan
 a=x/.2-j;b=y/.2-i
 return (1-b)*((1-a)*z[i,j]+a*z[i,j+1])+b*((1-a)*z[i+1,j]+a*z[i+1,j+1])
@njit(cache=True)
def known(mask,x,y):
 j=int(np.floor(x/.2+.5));i=int(np.floor(y/.2+.5))
 return 0<=i<128 and 0<=j<128 and not mask[i,j]
@njit(cache=True)
def mixture(v,err):
 v1=v+250.**2;l0=np.log(.98)-.5*(np.log(v)+err*err/v);l1=np.log(.02)-.5*(np.log(v1)+err*err/v1);hi=max(l0,l1);pi=np.exp(l0-hi)/(np.exp(l0-hi)+np.exp(l1-hi));ll=hi+np.log(np.exp(l0-hi)+np.exp(l1-hi));inv=pi/v+(1-pi)/v1;extra=err*err*(pi/v**2+(1-pi)/v1**2-inv*inv)
 return ll,pi,inv,inv-extra
@njit(cache=True)
def filt(z,sigma,hidden,ell,t,delta,lags,obs,prior,seed,N,mode):
 np.random.seed(seed);n=len(t);x=prior[0]+np.random.normal(0,.005,N);y=prior[1]+np.random.normal(0,.005,N);b=np.random.normal(0,np.radians(2),N);bg=np.random.normal(0,np.radians(1),N);sc=np.random.normal(0,.02,N)
 w=np.ones(N)/N;lw=np.zeros(N);m=np.zeros((N,3));P=np.zeros((N,3,3));lam=np.sqrt(3)/ell
 for j in range(N):P[j,0,0]=1;P[j,1,1]=1;P[j,2,2]=lam*lam
 out=np.zeros((n,8));cx=np.empty(N);sy=np.empty(N);qs=np.empty(N);pred=np.empty(N);ss=np.empty(N);ll=np.empty(N);used=0
 for k in range(n):
  if k:
   dd=np.hypot(delta[k,0],delta[k,1]);a=np.exp(-1/300);au=np.exp(-dd/.12725501317634969);e=np.exp(-lam*dd);fm=e*np.array([[1+lam*dd,dd],[-lam*lam*dd,1-lam*dd]]);F=np.zeros((3,3));F[0,0]=au;F[1:,1:]=fm;stat=np.diag(np.array([1.,1.,lam*lam]));Q=stat-F@stat@F.T
   for j in range(N):
    bg[j]=a*bg[j]+np.random.normal(0,np.radians(1)*np.sqrt(1-a*a));c=np.cos(b[j]+bg[j]);s=np.sin(b[j]+bg[j]);q=max(.5,1+sc[j]);cx[j]=c;sy[j]=s;qs[j]=q;x[j]+=(delta[k,0]*c-delta[k,1]*s)/q+np.random.normal(0,.0003);y[j]+=(delta[k,0]*s+delta[k,1]*c)/q+np.random.normal(0,.0003)
    # Explicit 3-state operations avoid per-particle matrix allocation.
    m0=au*m[j,0];m1=fm[0,0]*m[j,1]+fm[0,1]*m[j,2];m2=fm[1,0]*m[j,1]+fm[1,1]*m[j,2];m[j,0]=m0;m[j,1]=m1;m[j,2]=m2
    p00=P[j,0,0];p01=P[j,0,1];p02=P[j,0,2];p11=P[j,1,1];p12=P[j,1,2];p22=P[j,2,2];f00=fm[0,0];f01=fm[0,1];f10=fm[1,0];f11=fm[1,1]
    P[j,0,0]=au*au*p00+Q[0,0];P[j,0,1]=au*(f00*p01+f01*p02);P[j,0,2]=au*(f10*p01+f11*p02)
    P[j,1,1]=f00*f00*p11+2*f00*f01*p12+f01*f01*p22+Q[1,1]
    P[j,1,2]=f00*f10*p11+(f00*f11+f01*f10)*p12+f01*f11*p22+Q[1,2]
    P[j,2,2]=f10*f10*p11+2*f10*f11*p12+f11*f11*p22+Q[2,2]
    P[j,1,0]=P[j,0,1];P[j,2,0]=P[j,0,2];P[j,2,1]=P[j,1,2]
  supported=mode>0 and k>0;mass=0.;inlier_mass=0.
  if supported:
   for j in range(N):
    c=cx[j];s=sy[j];q=qs[j];p=0.;sig=0.;ok=True
    for h in range(3):
     xx=x[j]-(lags[k,h,0]*c-lags[k,h,1]*s)/q;yy=y[j]-(lags[k,h,0]*s+lags[k,h,1]*c)/q;wt=8/18 if h==1 else 5/18
     if mode>=2 and not known(hidden,xx,yy):ok=False
     p+=wt*point(z,xx,yy);sig+=wt*point(sigma,xx,yy)
    pred[j]=p if ok else np.nan;ss[j]=sig
    if ok and np.isfinite(p) and np.isfinite(sig):mass+=w[j]
   supported=mass>=(.99 if mode==3 else .01)
  if supported:
   ll[:]=np.nan
   for j in range(N):
    if not np.isfinite(pred[j]) or not np.isfinite(ss[j]):continue
    sig=ss[j];ph0=20*P[j,0,0]+sig*P[j,0,1];ph1=20*P[j,0,1]+sig*P[j,1,1];ph2=20*P[j,0,2]+sig*P[j,1,2];v=.01+20*ph0+sig*ph1;err=obs[k]-pred[j]-20*m[j,0]-sig*m[j,1];ll[j],pi,inv,adjust=mixture(v,err);inlier_mass+=w[j]*pi
    m[j,0]+=ph0*err*inv;m[j,1]+=ph1*err*inv;m[j,2]+=ph2*err*inv
    P[j,0,0]-=ph0*ph0*adjust;P[j,0,1]-=ph0*ph1*adjust;P[j,0,2]-=ph0*ph2*adjust;P[j,1,1]-=ph1*ph1*adjust;P[j,1,2]-=ph1*ph2*adjust;P[j,2,2]-=ph2*ph2*adjust
    P[j,1,0]=P[j,0,1];P[j,2,0]=P[j,0,2];P[j,2,1]=P[j,1,2]
   hi=np.nanmax(ll);den=0.;goodmass=0.
   for j in range(N):
    if np.isfinite(ll[j]):den+=w[j]*np.exp(ll[j]-hi);goodmass+=w[j]
   inlier_mass/=goodmass
   neutral=hi+np.log(den/goodmass)
   for j in range(N):lw[j]+=ll[j] if np.isfinite(ll[j]) else neutral
   w=np.exp(lw-np.max(lw));w/=w.sum();used+=1
  mx=w@x;my=w@y;rr=np.hypot(x-mx,y-my);r95=weighted95(rr,w);out[k]=[mx,my,r95,1/np.sum(w*w),used,int(supported),mass,inlier_mass]
  if supported and 1/np.sum(w*w)<N/2:
   cc=np.cumsum(w);cc[-1]=1.;idx=np.searchsorted(cc,(np.random.random()+np.arange(N))/N);x=x[idx];y=y[idx];b=b[idx];bg=bg[idx];sc=sc[idx];m=m[idx];P=P[idx]
   for j in range(N):x[j]+=np.random.normal(0,.001);y[j]+=np.random.normal(0,.001);b[j]+=np.random.normal(0,.0001);sc[j]+=np.random.normal(0,.0001)
   w[:]=1/N;lw[:]=0.
 return out
