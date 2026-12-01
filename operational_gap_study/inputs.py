"""Actual readings depend only on the finer true field and physical-error seeds."""
import numpy as np
from kernel import point

def make(row,native,geo_id):
 mid=int(row.mission);u=np.array([np.cos(row.theta),np.sin(row.theta)]);t=np.arange(801.);truth=np.array([row.cx,row.cy])+(t*.025-10)[:,None]*u;rng=np.random.default_rng([20261130026,mid]);bias=rng.normal(0,np.radians(2));scale=rng.normal(0,.02);bg=np.empty(801);bg[0]=rng.normal(0,np.radians(1));a=np.exp(-1/300)
 for k in range(1,801):bg[k]=a*bg[k-1]+rng.normal(0,np.radians(1)*np.sqrt(1-a*a))
 dd=np.vstack([np.zeros(2),np.diff(truth,axis=0)]);b=bias+bg;c=np.cos(b);s=np.sin(b);delta=np.column_stack([c*dd[:,0]+s*dd[:,1],-s*dd[:,0]+c*dd[:,1]])*(1+scale)+rng.normal(0,.0003,dd.shape);delta[0]=0;prefix=np.cumsum(delta,axis=0);lags=np.zeros((801,3,2));pts=lags.copy()
 for j,node in enumerate([-.3872983346207417,0,.3872983346207417]):
  tt=np.maximum(0,t-.275+node*.55)
  for axis in range(2):lags[:,j,axis]=prefix[:,axis]-np.interp(tt,t,prefix[:,axis]);pts[:,j,axis]=np.interp(tt,t,truth[:,axis])
 prior=truth[0]+rng.normal(0,.005,2);obs=rng.normal(0,.1,801);fr=np.random.default_rng([20261130027,int(geo_id)]);freq=(1/.127255)*np.sqrt((1-fr.uniform(0,.995,512))**-2-1);ang=fr.uniform(0,2*np.pi,512);kx=freq*np.cos(ang);ky=freq*np.sin(ang);ph=fr.uniform(0,2*np.pi,512)
 for k in range(801):obs[k]+=sum(w*(point(native,p[0]+.05,p[1]+.05,.1)+20*np.sqrt(2/512)*np.cos(p[0]*kx+p[1]*ky+ph).sum()) for w,p in zip([5/18,8/18,5/18],pts[k]))
 assert np.isfinite(obs).all();return dict(t=t,truth=truth,delta=delta,lags=lags,obs=obs,prior=prior,distance=t*.025,heading_bias_rad=bias,speed_scale=scale,heading_wander_rad=bg)
