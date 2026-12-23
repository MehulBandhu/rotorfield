"""Long-flight check with linearised curvature of local gravity. Input quantities stay paired."""
import long_run as run
from long_run import *
import subprocess
import ctypes as ct
C=Q/'curvature'
C.mkdir(exist_ok=True)
omega2=g/6371000.
def build():
    src=(Q/'fusion.cpp').read_text()
    src=src.replace('if(mode!=0){','''if(mode!=0){
            constexpr double w2=9.80665/6371000.;
            F(j,j)-=.5*w2*dt*dt;
            F(2+j,j)=-w2*dt;''')
    # Express acceleration in the launch tangent axes. The small curvature
    # projection of specific force is removed at the estimated position.
    src=src.replace('if(k){','if(k){\n            if(mode!=0)a+=Map<const D>(init)*(9.80665/6371000.);')
    # Visual flow correction uses the gravity-compensated motion over this tick.
    src=src.replace('+dt*.5*a[j]', '+dt*.5*(a[j]-x[j]*(9.80665/6371000.))')
    (C/'fusion.cpp').write_text(src)
    subprocess.run(['clang++','-std=c++17','-O3','-fPIC','-shared','-DNDEBUG','-I/opt/homebrew/include/eigen3',str(C/'fusion.cpp'),'-o',str(C/'fusion.dylib')],check=True)
raw_world=world
def spherical(*args):
    w,q=raw_world(*args)
    w['motion'][1][1][1:,:2]+=omega2*(w['truth'][:-1]-w['truth'][0])
    return w,q
def init():
    fx=ct.CDLL(str(C/'fusion.dylib')).estimate
    fx.argtypes=base.kernel.argtypes;fx.restype=None
    base.kernel=fx
    run.world=spherical
if __name__=='__main__':
    build()
    rows=[]
    with ProcessPoolExecutor(4,initializer=init) as pool:
        for j,row in enumerate(pool.map(solve,[(i,k) for i in range(100) for k in range(5)],chunksize=3)):
            rows.append(row)
            if (j+1)%100==0:print(j+1,flush=True)
    data={name:np.stack([r[0][name] for r in rows]) for name in rows[0][0]}
    assert all(v.shape==(500,1001) and np.isfinite(v).all() for v in data.values())
    flat=np.load(Q/'curves.npz')
    for name in ('Plan_T','Plan_none'):assert np.array_equal(data[name],flat[name])
    np.savez(C/'curves.npz',**data)
    pd.DataFrame([dict(route=h//5,draw=h%5,recd=r[2],**r[1]) for h,r in enumerate(rows)]).to_csv(C/'updates.csv',index=False)
    for name,v in data.items():
        print(name,np.median(v[:,[50,250,500,750,1000]],axis=0).round(1),'p95',round(np.percentile(v[:,-1],95),1))
    print('done')

