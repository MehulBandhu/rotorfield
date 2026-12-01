"""RBPF with skipped updates, irregular epochs and checkpoint-only scoring.

Same six marginalized field states as study.py. Separating process/resampling
random streams prevents a missed update from shifting subsequent process draws.
"""
import numpy as np
from numba import njit

@njit(cache=True)
def point(z,x,y):
    fx=x/.0375;fy=y/.0375;j=int(np.floor(fx));i=int(np.floor(fy))
    if i<0 or j<0 or i>=z.shape[0]-1 or j>=z.shape[1]-1:return np.nan
    a=fx-j;b=fy-i
    return (1-b)*((1-a)*z[i,j]+a*z[i,j+1])+b*((1-a)*z[i+1,j]+a*z[i+1,j+1])

@njit(cache=True)
def field_step(m,F):
    for j in range(m.shape[0]):
        u=m[j,1];du=m[j,2];e=m[j,3];de=m[j,4]
        m[j,1]=F[1,1]*u+F[1,2]*du;m[j,2]=F[2,1]*u+F[2,2]*du
        m[j,3]=F[3,3]*e+F[3,4]*de;m[j,4]=F[4,3]*e+F[4,4]*de
        m[j,5]*=F[5,5]

@njit(cache=True)
def filter_track(zmap,fmap,obs,valid,t,dist,tx,ty,drx,dry,Fs,Qs,P0,white,params,seed,N,score_idx):
    """params: bias-heading, wander-heading, bias-scale, wander-scale, tau, pos-noise m/sqrt(s)."""
    np.random.seed(seed)
    cx=tx[0]+np.random.normal(0,.05);cy=ty[0]+np.random.normal(0,.05)
    x=cx+np.random.normal(0,.05,N);y=cy+np.random.normal(0,.05,N)
    b0=np.random.normal(0,params[0],N);bg=np.random.normal(0,params[1],N)
    s0=np.random.normal(0,params[2],N);sg=np.random.normal(0,params[3],N)
    m=np.zeros((N,6));P=P0.copy();lw=np.zeros(N);w=np.ones(N)/N
    out=np.zeros((len(score_idx),14));iscore=0;worst=0.;over_time=0.;elapsed=0.;nused=0
    maxlog=np.zeros(N);errvec=np.zeros(N);cumw=np.zeros(N);indices=np.zeros(N,np.int64)
    for k in range(len(t)):
        dt=t[k]-t[k-1] if k else 0.
        if k:
            np.random.seed((seed+1000003*k)%2147483647)
            a=np.exp(-dt/params[4]);q=np.sqrt(1-a*a)
            dx=drx[k]-drx[k-1];dy=dry[k]-dry[k-1]
            qpos=params[5]*.001*np.sqrt(dt)
            for j in range(N):
                bg[j]=a*bg[j]+np.random.normal(0,params[1]*q)
                sg[j]=a*sg[j]+np.random.normal(0,params[3]*q)
                bb=b0[j]+bg[j];cs=np.cos(bb);sn=np.sin(bb);ss=1+s0[j]+sg[j]
                x[j]+=(dx*cs-dy*sn)/ss+np.random.normal(0,qpos)
                y[j]+=(dx*sn+dy*cs)/ss+np.random.normal(0,qpos)
            field_step(m,Fs[k]);P=Fs[k]@P@Fs[k].T+Qs[k]
        if valid[k]:
            nused+=1;mx=np.sum(w*x);my=np.sum(w*y)
            scale=point(fmap,mx,my)
            if not np.isfinite(scale):scale=1.
            H=np.array([1.,scale,0.,1.,0.,1.]);PH=P@H;S=H@PH+white**2
            for j in range(N):
                pred=point(zmap,x[j],y[j])+m[j,0]+scale*m[j,1]+m[j,3]+m[j,5]
                if np.isfinite(pred):
                    e=obs[k]-pred;lw[j]-=.5*e*e/S
                    for h in range(6):m[j,h]+=e*PH[h]/S
                else:lw[j]=-1e100
            P-=np.outer(PH,PH)/S;P=.5*(P+P.T)
            high=np.max(lw);total=0.
            for j in range(N):w[j]=np.exp(lw[j]-high);total+=w[j]
            w/=total
        mx=np.sum(w*x);my=np.sum(w*y)
        err=np.hypot(mx-tx[k],my-ty[k]);worst=max(worst,err)
        elapsed+=dt
        if err>.2:over_time+=dt
        if iscore<len(score_idx) and k==score_idx[iscore]:
            rr=np.sqrt((x-mx)**2+(y-my)**2);order=np.argsort(rr);cum=0.;r95=0.
            for j in range(N):
                cum+=w[order[j]]
                if cum>=.95:r95=rr[order[j]];break
            dx0=cx+drx[k]-drx[0];dy0=cy+dry[k]-dry[0]
            # Availability-time pose uses the last measured displacement for short-lag propagation;
            # evaluated by the caller against its actual future truth.
            out[iscore]=np.array([t[k],dist[k],err*1000,r95*1000,1. if err<=r95 else 0.,
                np.hypot(dx0-tx[k],dy0-ty[k])*1000,mx,my,nused,k+1,worst*1000,over_time/max(elapsed,1e-9),
                np.sum(w*(b0+bg)),np.sum(w*(s0+sg))])
            iscore+=1
        ess=1/np.sum(w*w)
        if valid[k] and ess<N/2:
            np.random.seed((seed+7919+15485863*k)%2147483647)
            cc=np.cumsum(w);cc[-1]=1.;u=np.random.random()/N;j=0
            for h in range(N):
                while cc[j]<u+h/N:j+=1
                indices[h]=j
            x=x[indices];y=y[indices];b0=b0[indices];bg=bg[indices];s0=s0[indices];sg=sg[indices];m=m[indices,:]
            for j in range(N):x[j]+=np.random.normal(0,.001);y[j]+=np.random.normal(0,.001)
            lw[:]=0.;w[:]=1/N
    return out

@njit(cache=True)
def grid_cost(zmap,obs,valid,px,py,Fs,Qs,P0,white,ox,oy,scale):
    """Full marginal likelihood on every candidate; no candidate pruning."""
    n=len(ox);m=np.zeros((n,6));P=P0.copy();cost=np.zeros(n);logp=np.zeros(n)
    H=np.array([1.,scale,0.,1.,0.,1.]);used=0
    for k in range(len(obs)):
        if k:field_step(m,Fs[k]);P=Fs[k]@P@Fs[k].T+Qs[k]
        if not valid[k]:continue
        used+=1;PH=P@H;S=H@PH+white**2
        for j in range(n):
            pred=point(zmap,px[k]+ox[j],py[k]+oy[j])+m[j,0]+scale*m[j,1]+m[j,3]+m[j,5]
            if np.isfinite(pred):
                e=obs[k]-pred;v=e*e/S;cost[j]+=v;logp[j]-=.5*v
                for h in range(6):m[j,h]+=e*PH[h]/S
            else:logp[j]=-1e100;cost[j]=1e100
        P-=np.outer(PH,PH)/S;P=.5*(P+P.T)
    return logp,cost,used

@njit(cache=True)
def grid_search(zmap,obs,valid,px,py,tx,ty,Fs,Qs,P0,white,ox,oy,scale,score_idx,cell):
    n=len(ox);m=np.zeros((n,6));P=P0.copy();cost=np.zeros(n);logp=np.zeros(n)
    H=np.array([1.,scale,0.,1.,0.,1.]);used=0;iscore=0;out=np.full((len(score_idx),12),np.nan)
    xmin=ox.min();xmax=ox.max();ymin=oy.min();ymax=oy.max()
    for k in range(len(obs)):
        if k:field_step(m,Fs[k]);P=Fs[k]@P@Fs[k].T+Qs[k]
        if valid[k]:
            used+=1;PH=P@H;S=H@PH+white**2
            for j in range(n):
                pred=point(zmap,px[k]+ox[j],py[k]+oy[j])+m[j,0]+scale*m[j,1]+m[j,3]+m[j,5]
                if np.isfinite(pred):
                    e=obs[k]-pred;v=e*e/S;cost[j]+=v;logp[j]-=.5*v
                    for h in range(6):m[j,h]+=e*PH[h]/S
                else:logp[j]=-1e100;cost[j]=1e100
            P-=np.outer(PH,PH)/S;P=.5*(P+P.T)
        if iscore<len(score_idx) and k==score_idx[iscore]:
            best=np.argmax(logp)
            if logp[best]<-1e90:iscore+=1;continue
            w=np.exp(logp-logp[best]);w/=w.sum();order=np.argsort(w)[::-1];cw=np.cumsum(w[order]);count=np.searchsorted(cw,.95)+1
            trueox=tx[k]-px[k];trueoy=ty[k]-py[k];truecell=np.argmin((ox-trueox)**2+(oy-trueoy)**2)
            inside=xmin<=trueox<=xmax and ymin<=trueoy<=ymax
            coverage=inside and w[truecell]>=w[order[min(count-1,n-1)]]
            near=(ox-ox[best])**2+(oy-oy[best])**2<=.2**2
            boundary=(ox-xmin<.5)|(xmax-ox<.5)|(oy-ymin<.5)|(ymax-oy<.5)
            ex=px[k]+ox[best];ey=py[k]+oy[best]
            out[iscore]=np.array([np.hypot(ex-tx[k],ey-ty[k])*1000,count*cell**2,np.sum(w[near]),cost[best],used,
                1. if coverage else 0.,ex,ey,np.sum(w[boundary]),np.sum(logp>-1e90)*cell**2,ox[best],oy[best]])
            iscore+=1
    return out
