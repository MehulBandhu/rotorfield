"""Matched offline experiment. The estimators never receive truth, final time or true progress."""
from long_curvature import *
import long_curvature as lc
import inspect
from scipy.ndimage import minimum_filter
from pathlib import Path
D=Path(__file__).resolve().parent
E=D.parents[2]/'docs/evidence'
L=C/'lock'
L.mkdir(exist_ok=True)
fx=ct.CDLL(str(D/'observed.dylib')).replay
fx.argtypes=[ptr,ct.c_int,ct.c_int,ct.c_int,ptr,ptr,ptr,ptr,ptr];fx.restype=None
fy=ct.CDLL(str(D/'sequential.dylib')).estimate
fy.argtypes=[*base.kernel.argtypes,ptr];fy.restype=None
def more_routes():
    valid=minimum_filter(np.isfinite(Z).view(np.uint8),size=635,mode='constant')
    used=set(zip(routes.x,routes.y))
    rem=[(i*37.5,j*37.5) for i in range(335,Z.shape[1]-330,336) for j in range(335,Z.shape[0]-330,336) if valid[j,i] and (i*37.5,j*37.5) not in used]
    r=np.random.default_rng(907601)
    assert len(rem)==81
    extra=[]
    for j,(x,y) in enumerate(r.permutation(rem)):
        extra.append(dict(x=x,y=y,turn=j%2,angle=r.uniform(0,2*np.pi),cluster=int(x//30000)+10*int(y//30000)))
    return pd.concat([routes,pd.DataFrame(extra)],ignore_index=True)
def setup(allr):
    run.routes=allr;init()
def addr(a):
    if a is None:return None
    assert a.flags.c_contiguous and a.dtype==np.float64
    return a.ctypes.data
def replay(x0,h,v,q,n):
    out=np.empty((n,6))
    fx(Z.ctypes.data,Z.shape[1],Z.shape[0],n,addr(x0),addr(h),addr(v),addr(q),addr(out))
    return out
def seq(m,q,h):
    x,acc=m
    out=np.empty((len(acc),6))
    fy(Z.ctypes.data,Z.shape[1],Z.shape[0],len(acc),1,15.,addr(x),addr(acc),addr(q),addr(out),addr(h))
    return out[::5]
regular=raw_world
src=inspect.getsource(regular).replace('def world(', 'def deviating(').replace('    truth=start+', '    heading+=np.deg2rad(2)*gaussian_filter1d(ou(rng(12),n,45),18)\n    truth=start+')
exec(src,run.__dict__)
deviating=run.deviating
def first_streak(flag,n):
    ix=np.flatnonzero(np.convolve(flag.astype(int),np.ones(n,int),'valid')==n)
    return ix[0] if len(ix) else -1
def stats(a,w):
    assert np.isfinite(a).all()
    err=np.linalg.norm(a[:,:2]-w['truth'][::5],axis=1)
    s=w['s'][::5];t=np.arange(len(a));vx,vy,c=a[:,2:5].T
    assert np.all(vx*vy>=c**2)
    rad=np.sqrt(5.991*(vx+vy+np.hypot(vx-vy,2*c))*.5)
    used=a[:,5];recent=used-used[np.maximum(0,t-10)]>=5
    eligible=(t>=60)&recent
    tight=eligible&(rad<=200)
    bad=(err>200)&tight
    onset=first_streak(bad,10)
    recovery=first_streak((t>=onset+10)&(err<100)&recent,10) if onset>=0 else -1
    end=min(len(err),np.searchsorted(s,18000.))
    cols=[err[-1],err[np.searchsorted(s,10000.)],np.median(err[60:end]),np.max(err),rad[-1],int(err[-1]>500),
          int(first_streak((err>200)&(t>=60),10)>=0),int(first_streak(tight,10)>=0),int(onset>=0),
          onset, recovery,int(recovery>=0),np.mean(tight[60:]),np.sum(bad),int(first_streak(bad,30)>=0),
          int(first_streak((err>100)&eligible&(rad<=100),10)>=0),int(first_streak((err>300)&eligible&(rad<=300),10)>=0)]
    return cols,np.column_stack([s,err,rad,used]).astype('f')
names="end_m km10_m midflight_m peak_m radius_end_m end_over500 excursion narrow false_lock start_s regain_s recovered tight_fraction false_seconds sustained30 threshold100 threshold300".split()
def trial(task):
    i,k,stress=task
    r=run.routes.iloc[i]
    lc.raw_world=deviating if stress else regular
    w,obs=spherical(i,k)
    m=w['motion'][1]
    x0=m[0][:2]
    v=filt(w['motion'][2],None,2,15.)
    v1=np.ascontiguousarray(v[::5,:2]);n=len(v1)
    snom=np.arange(401)*50.
    h=r.angle+r.turn*(.64*np.sin(snom*2*np.pi/6100)+.21*np.sin(snom*2*np.pi/2800))
    rows=[];traces={}
    def score(label,a,condition):
        cols,path=stats(a,w)
        rows.append([i,k,int(r.turn),int(r.cluster),condition,label,*cols])
        if condition=='base':traces[label]=path
    b='offset' if stress else 'base'
    score('VIO',v[::5],b)
    score('Plan_IMU',seq(m,None,h),b)
    score('IMU_PPM',filt(m,obs['T'],1,15.)[::5],b)
    score('VIO_PPM',filt(w['motion'][2],obs['T'],2,15.)[::5],b)
    score('Plan_VIO',replay(x0,h,v1,None,n),b)
    for case,scenario in ([('T',b)] if stress else [('T',b),('10nT','noisy'),('4x','aircraft')]):
        q=obs[case];q1=np.ascontiguousarray(q[::5])
        plan=replay(x0,h,None,q1,n)
        withimu=seq(m,q,h)
        score('Plan_PPM',plan,scenario)
        score('Plan_IMU_PPM',withimu,scenario)
        score('Plan_VIO_PPM',replay(x0,h,v1,q1,n),scenario)
        if k==0 and case=='T':
            assert np.array_equal(replay(x0,h,None,q1[:300],300),plan[:300])
            assert np.array_equal(seq((m[0],m[1][:1500]),q[:1500],h),withimu[:300])
            assert np.array_equal(filt(m,q,1,15.)[::5,:2],seq(m,q,None)[:,:2])
    return rows,traces
if __name__=='__main__':
    a=more_routes()
    rows=[]
    with ProcessPoolExecutor(4,initializer=setup,initargs=(a,)) as pool:
        for j,(rec,tr) in enumerate(pool.map(trial,[(i,k,s) for s in [0,1] for i in range(100,181) for k in range(5)],chunksize=4)):
            rows.extend(rec)
            if tr:np.savez(L/f'{j:03}.npz',**tr)
            if (j+1)%100==0:print(j+1,flush=True)
    cols=['route','draw','turn','cluster','scenario','method',*names]
    d=pd.DataFrame(rows,columns=cols)
    d.to_csv(L/'trials.csv',index=False)
    assert len(d)==405*22
    ref=D.parents[2]/'tmp/route-check/stress.csv'
    if ref.exists():
        z=pd.read_csv(ref)
        for m,key in {'Plan_PPM':'progress_mag','VIO':'vio','Plan_VIO':'plan_vio','VIO_PPM':'vio_mag','Plan_VIO_PPM':'plan_vio_mag'}.items():
            assert np.allclose(d[(d.method==m)&d.scenario.isin(['base','offset'])].end_m,z[key],atol=1e-6)
        print('All five archived baselines reproduced')
    d.to_csv(E/'lock-flights.csv',index=False,float_format='%.5f')
    s=d.groupby(['scenario','method']).agg(n=('end_m','size'),median=('end_m','median'),p95=('end_m',lambda x:x.quantile(.95)),enroute=('midflight_m','median'),over500=('end_over500','sum'),excursion=('excursion','sum'),tight=('narrow','sum'),lock=('false_lock','sum'),recovered=('recovered','sum'),coverage=('tight_fraction','mean'),lock30=('sustained30','sum'),th100=('threshold100','sum'),th300=('threshold300','sum'))
    print(s.round(2).to_string());s.round(5).to_csv(E/'lock-summary.csv')

