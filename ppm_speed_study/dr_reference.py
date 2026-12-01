"""Full-clock DR excursions and approximate Gaussian confidence ellipses."""
import numpy as np
import pandas as pd
from numba import njit
import stress as q

@njit(cache=True)
def covariance(dx,dy,dt,p):
    C=np.eye(2)*.05**2;ch=np.zeros(2);cs=np.zeros(2)
    for i in range(len(dx)):
        gh=np.array([-dy[i],dx[i]]);gs=np.array([dx[i],dy[i]])
        a=np.exp(-dt[i]/p[4]);ch*=a;cs*=a
        C+=p[1]**2*np.outer(gh,gh)+np.outer(ch,gh)+np.outer(gh,ch)
        C+=p[3]**2*np.outer(gs,gs)+np.outer(cs,gs)+np.outer(gs,cs)
        ch+=p[1]**2*gh;cs+=p[3]**2*gs
        C+=np.eye(2)*(p[5]*.001)**2*dt[i]+np.radians(.2)**2*np.outer(gh,gh)
    r=np.array([dx.sum(),dy.sum()]);jr=np.array([-r[1],r[0]])
    return C+p[0]**2*np.outer(jr,jr)+p[2]**2*np.outer(r,r)

params=[np.array([.00632455532,.00316227766,.00632455532,.00316227766,1800.,.05]),np.array([np.radians(2),np.radians(1),.02,0.,300.,.3])]
# Independent double-sum check for the colored-error covariance.
dx=np.array([.01,.02,-.01,.03]);dy=np.array([.02,-.01,.03,.01]);dt=np.ones(4);p=params[0]
gh=np.column_stack([-dy,dx]);gs=np.column_stack([dx,dy]);K=np.exp(-abs(np.arange(4)[:,None]-np.arange(4)[None,:])/p[4])
r=np.array([dx.sum(),dy.sum()]);jr=np.array([-r[1],r[0]])
direct=np.eye(2)*(.05**2+4*(p[5]*.001)**2)+np.radians(.2)**2*(gh.T@gh)+p[0]**2*np.outer(jr,jr)+p[2]**2*np.outer(r,r)+p[1]**2*(gh.T@K@gh)+p[3]**2*(gs.T@K@gs)
assert np.allclose(covariance(dx,dy,dt,p),direct,rtol=1e-9,atol=1e-12)

with np.load(q.BASE/'results/prepared.npz') as a:paths=a['paths']
rows=[]
for trial in range(100):
    rid=trial%12;rep=trial//12;ss,x,y=paths[rid]
    for speed in q.s.SPEEDS:
        sch,tg,dr,*_=q.common({'paths':paths},trial,speed,'moving',0)
        ds=q.position_time(sch,tg);tx=np.interp(ds,ss,x);ty=np.interp(ds,ss,y)
        offset=np.random.RandomState(8000+100*rid+10*rep+int(speed)).normal(0,.05,2)
        for grade,(px,py) in enumerate(dr):
            ex=tx[0]+offset[0]+px-tx;ey=ty[0]+offset[1]+py-ty;err=np.hypot(ex,ey)*1000
            C=covariance(np.diff(px),np.diff(py),np.diff(tg),params[grade]);ee=np.array([ex[-1],ey[-1]])
            covered=ee@np.linalg.solve(C,ee)<=5.991464547107979
            rows.append(dict(trial=trial,route=rid,speed=speed,aiding='set2' if grade else 'nominal',error_m=err[-1],max_error_m=err.max(),
                fraction_time_over200=np.sum(np.diff(tg)*(err[1:]>200))/tg[-1],ellipse_covered=covered,
                ellipse_semimajor95_m=np.sqrt(5.991464547107979*np.linalg.eigvalsh(C)[-1])*1000))
pd.DataFrame(rows).to_csv(q.ROOT/'results/dr_reference.csv',index=False)
print('1200 paired DR baselines: full-clock excursions and linearized 95% ellipse coverage saved')
