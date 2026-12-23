"""Paired 20 km position replays. All distances for scoring use truth only after estimation."""
import model as base
from model import *
from concurrent.futures import ProcessPoolExecutor
import hashlib
Q=R/'long'
kernel=ct.CDLL(str(Q/'fusion.dylib')).estimate
kernel.argtypes=base.kernel.argtypes
kernel.restype=None
base.kernel=kernel
routes=pd.read_csv(Q/'routes.csv')
cfg=json.loads((Q/'signal.json').read_text())
receiver=np.load(Q/'receiver.npy')
segs=[(a,b) for a,b in blocks if dd[a:b-1].sum()>20100]
target=15
dist=np.arange(0.,20001.,20.)
g=9.80665
def world(i,k,avg=True):
    row=routes.iloc[i]
    def rng(j):return np.random.default_rng([551008,i,k,j])
    r=rng(0);v=target*(1+r.normal(0,.019))
    n=round(20000/(dt*v))+1;t=np.arange(n)*dt
    wiggle=gaussian_filter1d(ou(r,n,40),12)
    ds=1+.032*wiggle[1:];ds*=20000/ds.sum()
    s=np.r_[0,np.cumsum(ds)]
    def course(x):return row.angle+row.turn*(.64*np.sin(x*2*np.pi/6100)+.21*np.sin(x*2*np.pi/2800))
    plan=np.vstack([np.zeros(2),unit(course((t[:-1]+dt/2)*target))*target*dt])
    start=np.array([row.x,row.y])-plan[:round(10000/(dt*target))+1].sum(axis=0)
    heading=course(s)+r.normal(0,.012)+.025*gaussian_filter1d(ou(r,n,55),15)
    truth=start+np.vstack([np.zeros(2),np.cumsum(unit(.5*(heading[1:]+heading[:-1]))*ds[:,None],axis=0)])
    vel=np.gradient(truth,dt,axis=0)
    alt=80.+r.normal(0,2.)+3*gaussian_filter1d(ou(r,n,21),12)
    r=rng(1);initpos=start+r.normal(0,3,2)
    v0=vel[0]+r.normal(0,prof['sigma_initial_velocity_per_axis_m_s'],2)
    # 0.09 deg/sqrt(h) and 0.008 m/s/sqrt(h) reference white terms.
    # Residual post-alignment bias, shared angular and acceleration disturbance unchanged.
    bias=r.normal(0,.0005*g,2);drift=r.normal(0,np.deg2rad(2)/3600,2)
    factor=1/np.sqrt(2) if avg else 1.
    arw=np.deg2rad(.09)/60;vrw=.008/60
    gyro=r.normal(0,np.deg2rad(.04)/60,(n,2))+rng(7).normal(0,arw*factor,(n,2))
    vibration=r.normal(0,.0005,(n,2))+rng(8).normal(0,vrw*factor,(n,2))
    tilt=drift*t[:,None]+np.cumsum(gyro*np.sqrt(dt),axis=0)
    acc=np.diff(vel,axis=0,prepend=vel[:1])/dt+bias+g*tilt+vibration/np.sqrt(dt)
    base.prof['gyro_white_density']=np.hypot(arw*factor,np.deg2rad(.04)/60)
    flow=visual(rng(2),truth,alt,row.turn)
    motion=[(np.r_[initpos,0.,0.],np.column_stack([plan,np.zeros_like(plan)])),
            (np.r_[initpos,v0],np.column_stack([acc,flow]))]
    motion.append(motion[1])
    r=rng(3);a,b=segs[r.integers(len(segs))]
    p=np.r_[0,np.cumsum(dd[a:b-1])]
    mismatch=np.interp(s+r.uniform(0,p[-1]-20000),p,res[a:b])
    if r.integers(2):mismatch=mismatch[::-1]
    off=np.array([1.,-1.])*37.5
    grad=np.abs(look(Z,truth+off)-look(Z,truth-off))/(2*np.linalg.norm(off))
    spatial=mismatch*(4.5+38.*grad)
    z=look(Z,truth)
    height=(alt-80.)*look(DZ,truth)
    platform=unit(heading)@r.normal(0,10,2)+ou(r,n,4.)*4.+5*wiggle
    slow=r.normal(0,100.)+np.cumsum(r.normal(0,.20*np.sqrt(dt),n))
    assert np.isfinite(z+height+spatial).all() and abs(s[-1]-20000)<1.e-4
    w=dict(truth=truth,s=s,t=t,common=z+height+spatial+slow,platform=platform,seed=(i,k,target),motion=motion)
    # Approximate the phase-fit sensitivity to a field varying during a readout.
    # Time weights are the cumulative derivative of a weighted phase regression.
    ix=np.arange(5,n,5);x=(np.arange(32)+.5)*.5/32
    env=np.exp(-2*x/cfg['t2']);wp=env*(x-env@x/env.sum())
    weights=np.cumsum(wp[::-1])[::-1]-.5*wp;weights/=weights.sum()
    win=t[ix,None]-.55+x
    e,quality=receiver[rng(4).integers(0,len(receiver),len(ix))].T
    keep=(rng(5).random(len(ix))>.05)&(quality>=.5)
    extra=rng(6).normal(0,np.sqrt(100-cfg['sd']**2),len(ix))
    def ppm(factor=1.,noisy=False):
        a=np.full((n,3),np.nan)
        val=np.interp(win,t,w['common']+factor*platform)@weights+e+(extra if noisy else 0.)
        a[ix,0]=np.where(keep,val,np.nan);a[ix,1:]=[10. if noisy else cfg['sd'],cfg['lag']]
        return a
    obs={'none':None,'T':ppm(),'10nT':ppm(noisy=True),'4x':ppm(4.),'5Hz':readings(w,full=False)['5Hz-25']}
    return w,obs
def solve(task,example=False):
    i,k=task
    w,q=world(i,k);paths={};traces={};use={}
    for mode,label in [(0,'Plan'),(1,'IMU'),(2,'VIO')]:
        m=w['motion'][mode]
        for case in (['none','T'] if mode==0 else list(q)):
            a=filt(m,q[case],mode,target)
            if i==0 and k==0:
                n=1000
                v=filt((m[0],m[1][:n]),None if q[case] is None else q[case][:n],mode,target)
                assert np.array_equal(a[:n],v)
                if case=='none':
                    off=q['T'].copy();off[:,0]=np.nan
                    assert np.array_equal(a,filt(m,off,mode,target))
            name=label+'_'+case
            paths[name]=a[:,:2]
            err=np.linalg.norm(paths[name]-w['truth'],axis=1)
            traces[name]=np.interp(dist,w['s'],err)
            use[name]=int(a[-1,5])
    # Include the full-noise reference on identical trajectories, magnetic inputs and shared errors.
    other,qo=world(i,k,False)
    assert np.array_equal(w['truth'],other['truth']) and np.array_equal(q['T'],qo['T'],equal_nan=True)
    for mode,label in [(1,'IMU'),(2,'VIO')]:
        for case in ['none','T']:
            a=filt(other['motion'][mode],q[case],mode,target)
            err=np.linalg.norm(a[:,:2]-other['truth'],axis=1)
            traces[label+'_'+case+'_ref']=np.interp(dist,w['s'],err)
    if example:return dict(truth=w['truth'],t=w['t'],s=w['s'],**paths)
    return traces,use,np.isfinite(q['T'][:,0]).sum()
if __name__=='__main__':
    sources=[Q/'routes.csv',Q/'signal.json',Q/'receiver.npy',Q/'fusion.cpp',R/'source.json',R/'withheld.npz']+[R.parent/f for f in ['model.py','long_signal.py','long_setup.py','long_run.py','LONG_METHOD.md']]
    fz={p.name:hashlib.sha256(p.read_bytes()).hexdigest() for p in sources}
    (Q/'manifest.json').write_text(json.dumps(fz,indent=2))
    rows=[]
    with ProcessPoolExecutor(4) as pool:
        for j,row in enumerate(pool.map(solve,[(i,k) for i in range(100) for k in range(5)],chunksize=3)):
            rows.append(row)
            if (j+1)%100==0:print(j+1,flush=True)
    data={name:np.stack([r[0][name] for r in rows]) for name in rows[0][0]}
    assert all(v.shape==(500,1001) and np.isfinite(v).all() for v in data.values())
    np.savez(Q/'curves.npz',**data)
    pd.DataFrame([dict(route=h//5,draw=h%5,recd=r[2],**r[1]) for h,r in enumerate(rows)]).to_csv(Q/'updates.csv',index=False)
    for name,v in data.items():
        print(name,np.median(v[:,[50,250,500,750,1000]],axis=0).round(1),'p95',round(np.percentile(v[:,-1],95),1))
    print('done')

