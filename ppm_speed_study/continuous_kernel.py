"""Causal regional/known-start navigation. No truth variables enter the filter."""
import numpy as np
from numba import njit
from stress_kernel import point

@njit(cache=True)
def weighted_radius(values,weights,target=.95):
    v=values.copy();w=weights.copy();lo=0;hi=len(v)-1
    while lo<hi:
        pivot=v[(lo+hi)//2];lt=lo;i=lo;gt=hi
        while i<=gt:
            if v[i]<pivot:
                v[lt],v[i]=v[i],v[lt];w[lt],w[i]=w[i],w[lt];lt+=1;i+=1
            elif v[i]>pivot:
                v[gt],v[i]=v[i],v[gt];w[gt],w[i]=w[i],w[gt];gt-=1
            else:i+=1
        below=np.sum(w[lo:lt]);equal=np.sum(w[lt:gt+1])
        if target<=below:hi=lt-1
        elif target<=below+equal:return pivot
        else:target-=below+equal;lo=gt+1
    return v[lo]

@njit(cache=True)
def navigate(zmap,fmap,t,delta,lag,span,obs,valid,white,prior,params,seed,N):
    """km positions; delta: aided displacement between availability epochs.

    prior = center E/N, half-width (uniform) or negative Gaussian sigma.
    lag = aided displacement from recording midpoint to availability.
    span = aided displacement across recording. Field error: marginalized
    offset + AR(1) spatial discrepancy, with a fixed 2% broad-outlier mixture.
    """
    np.random.seed(seed);n=len(t);out=np.zeros((n,17))
    x=np.empty(N);y=np.empty(N)
    for j in range(N):
        if prior[2]>0:x[j]=prior[0]+np.random.uniform(-prior[2],prior[2]);y[j]=prior[1]+np.random.uniform(-prior[2],prior[2])
        else:x[j]=prior[0]+np.random.normal(0,-prior[2]);y[j]=prior[1]+np.random.normal(0,-prior[2])
    b=np.random.normal(0,params[0],N);bg=np.random.normal(0,params[1],N);sc=np.random.normal(0,params[2],N)
    mc=np.zeros(N);mu=np.zeros(N);pcc=np.full(N,10000.);pcu=np.zeros(N);puu=np.full(N,20.**2)
    w=np.ones(N)/N;lw=np.zeros(N);idx=np.zeros(N,np.int64);used=0
    for k in range(n):
        dt=t[k]-t[k-1] if k else 0.;dd=np.hypot(delta[k,0],delta[k,1]);a=np.exp(-dd/.12725501317634969)
        aw=np.exp(-dt/300.);qw=params[1]*np.sqrt(1-aw*aw)
        for j in range(N):
            if k:
                bg[j]=aw*bg[j]+np.random.normal(0,qw)
                cs=np.cos(b[j]+bg[j]);sn=np.sin(b[j]+bg[j]);scale=max(.5,1+sc[j])
                qpos=params[3]*.001*np.sqrt(dt)
                x[j]+=(delta[k,0]*cs-delta[k,1]*sn)/scale+np.random.normal(0,qpos)
                y[j]+=(delta[k,0]*sn+delta[k,1]*cs)/scale+np.random.normal(0,qpos)
                mu[j]*=a;pcu[j]*=a;puu[j]=a*a*puu[j]+400*(1-a*a);pcc[j]+=dt/600.
        nis=0.;inlier=0.
        if valid[k]:
            used+=1
            for j in range(N):
                cs=np.cos(b[j]+bg[j]);sn=np.sin(b[j]+bg[j]);scale=max(.5,1+sc[j])
                lx=(lag[k,0]*cs-lag[k,1]*sn)/scale;ly=(lag[k,0]*sn+lag[k,1]*cs)/scale
                sx=(span[k,0]*cs-span[k,1]*sn)/scale;sy=(span[k,0]*sn+span[k,1]*cs)/scale
                mx=x[j]-lx;my=y[j]-ly
                # Three-point Gauss average over the recording window, never future data.
                c=.3872983346207417
                pred=(5*point(zmap,mx-c*sx,my-c*sy)+8*point(zmap,mx,my)+5*point(zmap,mx+c*sx,my+c*sy))/18
                g=point(fmap,mx,my)
                if not np.isfinite(pred) or not np.isfinite(g):lw[j]=-1e100;continue
                e=obs[k]-pred-mc[j]-g*mu[j]
                hc=pcc[j]+g*pcu[j];hu=pcu[j]+g*puu[j]
                s0=max(1e-8,hc+g*hu+white[k]**2);s1=s0+250.**2
                l0=np.log(.98)-.5*(np.log(s0)+e*e/s0);l1=np.log(.02)-.5*(np.log(s1)+e*e/s1)
                high=max(l0,l1);prob=np.exp(l0-high)/(np.exp(l0-high)+np.exp(l1-high));ll=high+np.log(np.exp(l0-high)+np.exp(l1-high))
                lw[j]+=ll
                nis+=w[j]*e*e/s0;inlier+=w[j]*prob
                inv=prob/s0+(1-prob)/s1;v=e*e*(prob/s0**2+(1-prob)/s1**2-inv**2)
                mc[j]+=hc*e*inv;mu[j]+=hu*e*inv
                pcc[j]=max(1e-9,pcc[j]-hc*hc*inv+hc*hc*v)
                pcu[j]=pcu[j]-hc*hu*inv+hc*hu*v
                puu[j]=max(1e-9,puu[j]-hu*hu*inv+hu*hu*v)
            high=np.max(lw);total=0.
            if high<-1e90:
                # No supported valid-map hypotheses: expose the failure, never reset to truth.
                out[k:,:]=np.nan;return out
            for j in range(N):w[j]=np.exp(lw[j]-high);total+=w[j]
            w/=total
        mx=np.sum(w*x);my=np.sum(w*y);rr=np.sqrt((x-mx)**2+(y-my)**2);r95=weighted_radius(rr,w)
        mass=np.sum(w*(rr<=.2));ess=1/np.sum(w*w)
        mb=np.sum(w*(b+bg));ms=np.sum(w*sc)
        vb=np.sum(w*(b+bg-mb)**2);vs=np.sum(w*(sc-ms)**2)
        out[k]=np.array([t[k],mx,my,r95,mass,ess,used,mb,ms,np.sqrt(vb),np.sqrt(vs),np.sum(w*mc),np.sum(w*mu),1. if valid[k] else 0.,dd,nis if valid[k] else np.nan,inlier if valid[k] else np.nan])
        if valid[k] and ess<N/2:
            cc=np.cumsum(w);cc[-1]=1.;u=np.random.random()/N;j=0
            for h in range(N):
                while cc[j]<u+h/N:j+=1
                idx[h]=j
            x=x[idx];y=y[idx];b=b[idx];bg=bg[idx];sc=sc[idx];mc=mc[idx];mu=mu[idx];pcc=pcc[idx];pcu=pcu[idx];puu=puu[idx]
            # shortcut: 1 m/.006 deg/.01% regularization; finite-support sensitivity is tested explicitly.
            for j in range(N):x[j]+=np.random.normal(0,.001);y[j]+=np.random.normal(0,.001);b[j]+=np.random.normal(0,.0001);sc[j]+=np.random.normal(0,.0001)
            w[:]=1/N;lw[:]=0.
    return out
