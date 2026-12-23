"""Synthetic 2-D replay on GSI Block-8. All arrays in SI units except magnetic field (nT)."""
from pathlib import Path
import ctypes as ct,json
import numpy as np,pandas as pd
from scipy.ndimage import map_coordinates,gaussian_filter1d
from scipy.signal import lfilter
R=Path(__file__).parent/'results'
Z,G,DZ=[np.load(R/(k+'.npy'),mmap_mode='r') for k in ('grid','gradient','dz')]
routes=pd.read_csv(R/'routes.csv')
bank=np.load(R/'bank.npy')
prof=json.load(open(R.parents[2]/'survey_reference/explorer/demo/f450_return_study/input_profile.json'))
line=np.load(R/'withheld.npz')
dd=np.hypot(np.diff(line['x']),np.diff(line['y']))
ix=np.r_[0,1+np.flatnonzero((dd>90)|(np.diff(line['line'])!=0)),len(dd)+1]
blocks=[(a,b) for a,b in zip(ix,ix[1:]) if b-a>260 and dd[a:b-1].sum()>10100]
# Normalise heavy-tailed empirical spatial sequences, then adjust for synthetic route gradient.
res=(line['obs']-line['pred'])/(4.5+38*line['g'])
dt=.2
kernel=ct.CDLL(str(R/'fusion.dylib')).estimate
ptr=ct.c_void_p
kernel.argtypes=[ptr,ct.c_int,ct.c_int,ct.c_int,ct.c_int,ct.c_double,ptr,ptr,ptr,ptr]
kernel.restype=None
def filt(m,s,kind,speed):
    init,data=m; out=np.empty((len(data),6))
    assert init.flags.c_contiguous and data.flags.c_contiguous and (s is None or s.flags.c_contiguous)
    assert init.dtype==data.dtype==np.float64 and (s is None or s.dtype==np.float64)
    kernel(Z.ctypes.data,Z.shape[1],Z.shape[0],len(data),kind,float(speed),init.ctypes.data,data.ctypes.data,None if s is None else s.ctypes.data,out.ctypes.data)
    assert np.isfinite(out).all() and (out[:,2:4]>=0).all()
    return out
def ou(r,n,tau,d=1):
    a=np.exp(-dt/tau)
    u=r.normal(size=(n,d));u[1:]*=np.sqrt(1-a*a)
    return lfilter([1],[1,-a],u,axis=0).reshape(n) if d==1 else lfilter([1],[1,-a],u,axis=0)
def look(z,p):
    return map_coordinates(z,(p[:,::-1]/37.5).T,order=1,mode='constant',cval=np.nan).astype(float)
def unit(a):
    return np.column_stack([np.cos(a),np.sin(a)])
def visual(r,truth,alt,turn):
    # Project pairs of static ground features into roll/pitch compensated nadir camera coordinates.
    n=len(alt); count=24;f=640.
    disp=np.diff(truth,axis=0,prepend=truth[:1])
    yaw=r.normal(0,.009)+.0035*ou(r,n,180.)+np.cumsum(r.normal(0,prof['gyro_white_density']*np.sqrt(dt),n))
    heights=alt*(1+r.normal(0,.010))+ou(r,n,40.)*.35
    a0=np.roll(alt,1);h0=np.roll(heights,1)
    terrain=r.uniform(-2.,2.,(n,count))
    p0=r.uniform([-520,-292],[520,292],(n,count,2))
    ground=(a0[:,None]-terrain)[:,:,None]*p0/f
    p1=f*(ground-disp[:,None,:])/(alt[:,None]-terrain)[:,:,None]
    px=r.normal(0,.35,(2,n,count,2));errors=r.uniform(-55.,55.,(n,count,2))
    bad=r.random((n,count))<.04
    p1[bad]+=errors[bad]
    rays=((p0+px[0])*h0[:,None,None]-(p1+px[1])*heights[:,None,None])/(f*dt)
    flow=np.median(rays,axis=1)
    # Nadir derotation imperfect. Ground-plane scale and yaw errors persist over many frames.
    rot=flow*np.cos(yaw[:,None])+flow[:,::-1]*np.sin(yaw[:,None])*[-1,1]
    rot+=r.normal(0,.038,(n,2))
    rot[r.random(n)<.025]=np.nan
    return rot
def world(rid,draw,speed):
    row=routes.iloc[rid]
    def rng(k):return np.random.default_rng([418922,rid,draw,speed,k])
    r=rng(0);pace=r.normal(0,.019)
    n=round(10000/(dt*speed*(1+pace)))+1
    t=np.arange(n)*dt
    wiggle=gaussian_filter1d(ou(r,n,40),12)
    ds=1+.032*wiggle[1:];ds*=10000/ds.sum()
    s=np.r_[0,np.cumsum(ds)]
    def course(x):return row.angle+row.turn*(.64*np.sin(x*2*np.pi/6100)+.21*np.sin(x*2*np.pi/2800))
    dp=unit(course(t*speed+speed*dt/2))*speed*dt
    plan=np.vstack([np.zeros(2),dp[:-1]])
    start=row[['x','y']].to_numpy(float)-plan[:round(5000/(dt*speed))+1].sum(axis=0)
    heading=course(s)+r.normal(0,.012)+.025*gaussian_filter1d(ou(r,n,55),15)
    truth=start+np.vstack([np.zeros(2),np.cumsum(unit(.5*(heading[1:]+heading[:-1]))*ds[:,None],axis=0)])
    vel=np.gradient(truth,dt,axis=0)
    alt=80.+r.normal(0,2.)+3*gaussian_filter1d(ou(r,n,21),12)
    # Equivalent short-coast IMU model. A single, shared inertial history feeds every estimator.
    r=rng(1)
    initpos=start+r.normal(0,3,2)
    v0=vel[0]+r.normal(0,prof['sigma_initial_velocity_per_axis_m_s'],2)
    slope=9.80665*prof['sigma_effective_tilt_rate_per_axis_rad_s']*ou(r,n,42.,2)
    innov=np.vstack([r.normal(0,prof['sigma_effective_acceleration_per_axis_m_s2'],(1,2)),dt*slope[:-1]])
    bias=lfilter([1],[1,-np.exp(-dt/110)],innov,axis=0)
    bias+=np.cumsum(r.normal(0,9.80665*prof['gyro_white_density']*np.sqrt(dt),(n,2)),axis=0)
    acc=np.diff(vel,axis=0,prepend=vel[:1])/dt+bias+r.normal(0,prof['accel_white_density']/np.sqrt(dt),(n,2))
    flow=visual(rng(2),truth,alt,row.turn)
    motion=[(np.r_[initpos,0.,0.],np.ascontiguousarray(np.column_stack([plan,np.zeros_like(plan)]))),
            (np.r_[initpos,v0],np.ascontiguousarray(np.column_stack([acc,flow])))]
    motion.append(motion[1])
    r=rng(3);a,b=blocks[r.integers(len(blocks))]
    p=np.r_[0,np.cumsum(dd[a:b-1])]
    unmatched=np.interp(s+r.uniform(0,p[-1]-10000),p,res[a:b])
    if r.integers(2):unmatched=unmatched[::-1]
    # Projection of local gradient onto the survey cross-line axis
    off=np.array([1.,-1.])*37.5
    grad=np.abs(look(Z,truth+off)-look(Z,truth-off))/(2*np.linalg.norm(off))
    spatial=unmatched*(4.5+38.*grad)
    z=look(Z,truth)
    height=(alt-80.)*look(DZ,truth)
    platform=unit(heading)@r.normal(0,10,2)+ou(r,n,4.)*4.+5*wiggle
    slow=r.normal(0,100.)+np.cumsum(r.normal(0,.20*np.sqrt(dt),n))
    assert np.isfinite(z+height+spatial).all() and abs(s[-1]-10000)<1.e-4
    return dict(t=t,s=s,truth=truth,motion=motion,z=z,common=z+height+slow+spatial,
                platform=platform,seed=(rid,draw,speed),height=height,spatial=spatial)
def readings(w,which='base',full=True):
    t=w['t'];n=len(t);r=np.random.default_rng([321,*w['seed']])
    field=w['common']+w['platform']*(.2 if which=='quiet' else 4. if which=='strong' else 1.)
    if which=='burst':field=field+np.where((t>=.48*t[-1])&(t<.48*t[-1]+30),90.,0.)
    ret={}
    for family,period,lag,exposure,noise in [('Lite',23,1.1,1.,[.5]),('1',5,.295,.55,[5,10,25,50]),('5',1,.07,.10,[5,10,25,50])]:
        k=np.arange(period,n,period)
        window=t[k,None]-lag+np.linspace(-.5,.5,9)*exposure
        value=np.interp(window,t,field).mean(axis=1)
        eps=r.normal(size=len(k))
        ok=r.random(len(k))>dict(Lite=.07,**{'1':.05,'5':.08})[family]
        for sigma in noise:
            label='Lite' if family=='Lite' else family+'Hz-'+str(sigma)
            if not full and label not in ['Lite','1Hz-10','5Hz-25']:continue
            a=np.full((n,3),np.nan);a[k,0]=np.where(ok,value+sigma*eps,np.nan);a[k,1:]=[sigma,lag]
            ret[label]=a
        if family=='5' and full:
            a=ret['5Hz-25']
            last=np.arange(5,n,5); ids=last[:,None]-np.arange(5)[None,:]
            m=a[ids,0];keep=np.isfinite(m);count=keep.sum(axis=1)
            b=np.full_like(a,np.nan);kk=count>=2;sel=last[kk]
            b[sel,0]=np.nansum(m[kk],axis=1)/count[kk];b[sel,1]=25/np.sqrt(count[kk])
            b[sel,2]=lag+(keep[kk]@np.arange(5))*dt/count[kk]
            ret['binned']=b
            errors,quality=bank[r.integers(0,len(bank),len(k))].T
            b=np.full_like(a,np.nan);b[k,0]=np.where(ok&(quality>=.50),value+errors,np.nan);b[k,1:]=[16.2,lag]
            ret['waveform']=b
            b=a.copy();ids=np.flatnonzero(np.isfinite(b[:,0]));b[ids,0]=r.permutation(b[ids,0])
            ret['shuffle']=b
    return ret

