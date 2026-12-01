"""Recording-only copy of stress_kernel.grid_search; verified against saved outputs."""
import numpy as np
from numba import njit
from stress_kernel import point,field_step

@njit(cache=True)
def grid_replay(zmap,obs,valid,px,py,tx,ty,Fs,Qs,P0,white,ox,oy,scale,score_idx,cell,snapshot_idx,snapshots):
    n=len(ox);m=np.zeros((n,6));P=P0.copy();cost=np.zeros(n);logp=np.zeros(n)
    H=np.array([1.,scale,0.,1.,0.,1.]);used=0;iscore=0;out=np.full((len(score_idx),12),np.nan)
    jsnap=0; xmin=ox.min();xmax=ox.max();ymin=oy.min();ymax=oy.max()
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
        if jsnap<len(snapshot_idx) and k==snapshot_idx[jsnap]:
            high=np.max(logp)
            if high>-1e90:
                ww=np.exp(logp-high);ww/=ww.sum();snapshots[jsnap,:]=ww
            jsnap+=1
    return out
