"""Build isolated 20 km experiment inputs. Keep the original 10 km files immutable."""
from model import *
from scipy.ndimage import minimum_filter
import subprocess
Q=R/'long'
Q.mkdir(exist_ok=True)
valid=minimum_filter(np.isfinite(Z).view(np.uint8),size=635,mode='constant')
rng=np.random.default_rng(812242)
centers=[(i*37.5,j*37.5,np.median(G[j-104:j+105:3,i-104:i+105:3])) for i in range(335,Z.shape[1]-330,336) for j in range(335,Z.shape[0]-330,336) if valid[j,i]]
rows=[]
for band,a in enumerate(np.array_split(np.array(sorted(centers,key=lambda x:x[2])),3)):
    for k,(x,y,grad) in enumerate(rng.permutation(a)[:[34,33,33][band]]):
        rows.append([x,y,grad,band,(k+band)%2,rng.uniform(0,np.pi*2),int(x//30000)+10*int(y//30000)])
d=pd.DataFrame(rows,columns='x y gradient band turn angle cluster'.split())
assert len(d)==100 and d.turn.sum()==50
d.to_csv(Q/'routes.csv',index_label='id')
# A calibrated residual tilt accumulates under gyro bias. No artificial decay to zero.
# Priors rounded up. No variation by method or route. Use the same causal EKF.
code=(R.parent/'fusion.cpp').read_text()
for a,b in [('ab=exp(-dt/90.),sl=exp(-dt/32.)','ab=1.,sl=1.'),('sq(.05);P(6+j,6+j)=sq(.0059)','sq(.005);P(6+j,6+j)=sq(.00010)'),('Q(6+j,6+j)=sq(.0059)*(1-sl*sl);','Q(4+j,4+j)=sq(.00023)*dt;'),('sq(.003)*dt','sq(.00055)*dt')]:
    assert code.count(a)==1
    code=code.replace(a,b)
(Q/'fusion.cpp').write_text(code)
subprocess.run(['clang++','-std=c++17','-O3','-fPIC','-shared','-DNDEBUG','-I/opt/homebrew/include/eigen3',str(Q/'fusion.cpp'),'-o',str(Q/'fusion.dylib')],check=True)
print('ok',len(centers),d.cluster.nunique())

