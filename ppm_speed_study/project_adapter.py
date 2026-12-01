"""Run the existing project filter on the current study's causal sensor inputs."""
import sys, copy
from pathlib import Path
from functools import lru_cache
from types import SimpleNamespace
import numpy as np
import stress as q
import study
import field_kernel as fk
from fl.filt import matern32_step, matern32_fit
sys.path.insert(0,str(Path.home()/'Projects/orca-magnav-drive/present'))
import navsim as ns
BASE_AIR=ns.SIG_POS
BASE_GROUND=ns.SIG_POS_GS

@lru_cache(maxsize=1)
def field_model():
    sp=q.GSISpectra({}) if hasattr(q,'GSISpectra') else study.GSISpectra({})
    r=np.r_[np.linspace(.005,2,100),np.linspace(2.5,30,56)]
    cv=sp.cov(lambda k:sp.P_sub(k,.1),np.r_[0,r])
    su=.4473538267827184*np.sqrt(cv[0]);ell=matern32_fit(r,cv[1:]/cv[0])
    F=np.eye(10);Q=np.zeros((10,10));P=np.zeros((10,10));P[0,0]=10000
    for i,s,l in [(1,su,ell),(3,2.,.5)]:
        F[i:i+2,i:i+2],Q[i:i+2,i:i+2],P[i:i+2,i:i+2]=matern32_step(s,l,.025)
    a=np.exp(-1/1800);F[5,5]=a;Q[5,5]=25*(1-a*a);P[5,5]=25
    return SimpleNamespace(sig_U=su,ell_U=ell,sig_E=2.,ell_E=.5,sig_D=5.,tau_D=1800.,c0_sig=100.,F=F,Q=Q,P0=P,R=1.,H=lambda psi:np.array([1.,1.,0.,1.,0.,1.,np.cos(psi),np.sin(psi),np.cos(2*psi),np.sin(2*psi)]))

def create(ctx,ci,center,wind,N,seed):
    nm=copy.deepcopy(field_model());nm.R=q.CASES[ci][4]**2
    cls=ns.WindPF if ctx['aiding']=='air' else ns.GroundPF
    pf=cls(None,nm,None,N,np.random.default_rng(seed),rough_km=ns.ROUGH)
    pf.init(*center,wind);pf.aid=ctx['aiding'];pf.last_dt=None;pf.psi_m=0.
    return pf,None

def propagate(pf,disp,dt,seed=None):
    ns.SIG_POS=BASE_AIR*np.sqrt(dt);ns.SIG_POS_GS=BASE_GROUND*np.sqrt(dt)
    a=np.exp(-dt/pf.nm.tau_D);pf.nm.F[5,5]=a;pf.nm.Q[5,5]=pf.nm.sig_D**2*(1-a*a)
    if pf.last_dt is None or abs(pf.last_dt-dt)>1e-9:pf._steps={}
    pf.last_dt=dt;pf.psi_m=np.arctan2(disp[0],disp[1])
    if pf.aid=='air':pf.predict(np.linalg.norm(disp)/dt,pf.psi_m,dt)
    else:pf.predict(*(disp/dt),dt)

def coordinates(pf,lags):
    b=pf.b0+pf.bg;c=np.cos(b)/(1+pf.sa);s=np.sin(b)/(1+pf.sa)
    wind=pf.w_est+pf.d0+pf.s-pf.s0 if pf.aid=='air' else np.zeros((pf.N,2))
    x=pf.x[:,None]-c[:,None]*lags[:,0]+s[:,None]*lags[:,1]-wind[:,0,None]*lags[:,2]
    y=pf.y[:,None]-s[:,None]*lags[:,0]-c[:,None]*lags[:,1]-wind[:,1,None]*lags[:,2]
    return x,y

def prediction(pf,z,z20,z40,lags,hs,quad):
    x,y=coordinates(pf,lags);out=np.zeros(pf.N)
    for j,h in enumerate(hs):
        lo,hi=(z,z20) if h<=20 else (z20,z40);a=h/20 if h<=20 else (h-20)/20
        if h<0 or h>40:return np.full(pf.N,np.nan)
        out+=quad[j]*((1-a)*study.lookup(lo,x[:,j],y[:,j])+a*study.lookup(hi,x[:,j],y[:,j]))
    return out

def update(pf,w,z,z20,z40,fmap,obs,white,lags,hs,quad,seed=None):
    pred=prediction(pf,z,z20,z40,lags,hs,quad)
    if not np.isfinite(pred).any():return pf,None,np.nan,0.,False
    pf.pred=lambda x,y,h:pred
    wt=pf._w();xx,yy=coordinates(pf,lags);x=float(wt@(xx@quad));y=float(wt@(yy@quad));h=float(hs@quad)
    g=fk.point(fmap,x,y)
    deriv=(fk.point(z20,x,y)-fk.point(z,x,y))/20 if h<=20 else (fk.point(z40,x,y)-fk.point(z20,x,y))/20
    us=np.sqrt(g*g+(deriv*5/pf.nm.sig_U)**2)
    if not np.isfinite(us):us=1.
    nis=pf.update(obs,pf.psi_m,h,u_scale=us)
    return pf,None,nis,1.,True

def estimate(pf,w=None):
    wt=pf._w();mean=np.zeros(10);mean[:2]=[wt@pf.x,wt@pf.y];mean[2]=wt@(pf.b0+pf.bg);mean[4]=wt@pf.sa;mean[5:7]=pf.wind()
    rad=np.hypot(pf.x-mean[0],pf.y-mean[1]);order=np.argsort(rad);r95=rad[order[min(np.searchsorted(np.cumsum(wt[order]),.95),pf.N-1)]]
    c=np.cos(pf.b0+pf.bg)/(1+pf.sa);s=np.sin(pf.b0+pf.bg)/(1+pf.sa)
    return mean,r95,float(wt@(rad<=.2)),float(1/np.sum(wt*wt)),float(wt@c),float(wt@s)
