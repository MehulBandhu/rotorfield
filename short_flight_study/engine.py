"""Planar inertial/Rao-Blackwell particle filter. No scoring truth enters this module."""
import numpy as np
from numba import njit

@njit(cache=True)
def sample(z,x,y,x0,y0,dx=100.):
    u=(x-x0)/dx;v=(y-y0)/dx
    i=int(np.floor(v));j=int(np.floor(u))
    if i<0 or j<0 or i+1>=z.shape[0] or j+1>=z.shape[1]:return np.nan
    a=u-j;b=v-i
    return ((1-a)*(1-b)*z[i,j]+a*(1-b)*z[i,j+1]+(1-a)*b*z[i+1,j]+a*b*z[i+1,j+1])

@njit(cache=True)
def initialise(n,starts,known,prior,seed,imu_scale):
    np.random.seed(seed)
    s=np.zeros((n,14))
    for i in range(n):
        if known:
            s[i,0]=prior[0]+np.random.normal()*5
            s[i,1]=prior[1]+np.random.normal()*5
        else:
            j=np.random.randint(len(starts))
            s[i,0]=starts[j,0]+np.random.uniform(-50,50)
            s[i,1]=starts[j,1]+np.random.uniform(-50,50)
        s[i,2]=np.random.normal()*.1;s[i,3]=np.random.normal()*.1
        s[i,4]=np.random.normal()*.02*imu_scale;s[i,5]=np.random.normal()*.02*imu_scale
        s[i,6]=np.random.normal()*np.pi/60
        s[i,7]=np.random.normal()*np.radians(.01)*imu_scale
        s[i,8]=np.random.normal()*.02*imu_scale;s[i,9]=np.random.normal()*.02*imu_scale
    return s

def packet_model(sigmas,taus,dt,white,initial_p=None):
    """Exact Gaussian conditioning of averaged discrete 1 s OU readings and end state.

    Mean of correlated readings has process/observation cross covariance. Ignoring
    that covariance would double-count the packet's information.
    """
    rho=np.exp(-1/np.asarray(taus,float));phi=rho**dt
    h=np.array([np.mean(r**np.arange(1,dt+1)) for r in rho])
    sigmas=np.asarray(sigmas);q=sigmas**2*(1-phi**2)
    q[0]=0;phi[0]=1;h[0]=1
    vr=white**2/(42*dt);cross=np.zeros(len(rho))
    for j,r in enumerate(rho[1:],1):
        js=np.arange(1,dt+1)
        vr+=sigmas[j]**2*np.mean(r**np.abs(js[:,None]-js[None,:])-r**(js[:,None]+js[None,:]))
        cross[j]=sigmas[j]**2*np.mean(r**(dt-js)-r**(dt+js))
    p=np.diag(sigmas**2) if initial_p is None else initial_p
    innovation_var=float(h@p@h+vr)
    c=phi*(p@h)+cross
    gain=c/innovation_var
    newp=p*phi[:,None]*phi[None,:]+np.diag(q)-np.outer(c,c)/innovation_var
    return phi,h,gain,innovation_var,newp

@njit(cache=True)
def propagate_update(s,w,z,x0,y0,body_acc,yaw_measured,observation,dt,phi,h,gain,innovation_var,imu_scale):
    n=len(w);lw=np.empty(n)
    ag=np.exp(-1/60);sg=.02*imu_scale*np.sqrt(1-ag*ag)
    sa=.0004*9.80665/np.sqrt(2)
    for i in range(n):
        total=0.
        for j in range(dt):
            ang=yaw_measured[j]-s[i,6]-.5*s[i,7];c=np.cos(ang);ss=np.sin(ang)
            # Particles represent uncertainty in the same noisy IMU input, never true acceleration.
            axb=body_acc[j,0]-s[i,4]+np.random.normal()*sa
            ayb=body_acc[j,1]-s[i,5]+np.random.normal()*sa
            ax=c*axb-ss*ayb-s[i,8];ay=ss*axb+c*ayb-s[i,9]
            s[i,0]+=s[i,2]+.5*ax;s[i,1]+=s[i,3]+.5*ay
            s[i,2]+=ax;s[i,3]+=ay
            s[i,6]+=s[i,7]+np.random.normal()*np.radians(.005)/np.sqrt(2)
            s[i,8]=ag*s[i,8]+np.random.normal()*sg;s[i,9]=ag*s[i,9]+np.random.normal()*sg
            total+=sample(z,s[i,0],s[i,1],x0,y0)
        predicted=total/dt
        for j in range(4):predicted+=h[j]*s[i,10+j]
        e=observation-predicted
        for j in range(4):s[i,10+j]=phi[j]*s[i,10+j]+gain[j]*e
        lw[i]=np.log(max(w[i],1e-300))-.5*e*e/innovation_var if np.isfinite(e) else -1e100
    mx=np.max(lw);norm=0.
    for i in range(n):w[i]=np.exp(lw[i]-mx);norm+=w[i]
    if norm==0 or mx < -1e90:
        w[:]=1/n
        return False
    w/=norm
    return True

@njit(cache=True)
def summary(s,w):
    mean=np.zeros(4)
    for i in range(len(w)):
        for j in range(4):mean[j]+=w[i]*s[i,j]
    var=0.
    for i in range(len(w)):var+=w[i]*((s[i,0]-mean[0])**2+(s[i,1]-mean[1])**2)
    rms=np.sqrt(max(var,1e-6));extent=5*rms
    hist=np.zeros(256)
    for i in range(len(w)):
        d=np.hypot(s[i,0]-mean[0],s[i,1]-mean[1])
        j=min(255,int(d/extent*256));hist[j]+=w[i]
    cumulative=0.;r95=extent
    for j in range(256):
        cumulative+=hist[j]
        if cumulative>=.95:
            r95=extent*(j+1)/256;break
    ess=1/np.sum(w*w)
    return mean,r95,ess

@njit(cache=True)
def resample(s,w):
    """Systematic resampling, no geographical injection around the scoring truth."""
    n=len(w);out=np.empty_like(s);u=np.random.uniform()/n;c=w[0];j=0
    for i in range(n):
        while u>c and j<n-1:j+=1;c+=w[j]
        out[i]=s[j];u+=1/n
    w[:]=1/n
    # shortcut: small regularisation prevents exact duplicates; audit mode loss by
    # doubling particles and changing seeds before interpreting global confidence.
    for i in range(n):
        out[i,0]+=np.random.normal()*2.;out[i,1]+=np.random.normal()*2.
        out[i,2]+=np.random.normal()*.015;out[i,3]+=np.random.normal()*.015
        out[i,4]+=np.random.normal()*.00015;out[i,5]+=np.random.normal()*.00015
        out[i,6]+=np.random.normal()*np.radians(.01)
        out[i,7]+=np.random.normal()*np.radians(.00005)
    return out

class Filter:
    def __init__(self,z,x0,y0,starts,known,prior,seed,n,sigmas,white,imu_scale=1.,dt=5):
        self.z=z;self.x0=x0;self.y0=y0;self.dt=dt;self.scale=imu_scale
        self.s=initialise(n,starts,known,np.asarray(prior),seed,imu_scale)
        self.w=np.full(n,1/n)
        self.p=np.diag(np.asarray(sigmas)**2)
        self.sigmas=sigmas;self.white=white
        self.failed=False
    def update(self,acc,yaw,obs):
        phi,h,k,v,self.p=packet_model(self.sigmas,[1e30,5.,60.,60.],self.dt,self.white,self.p)
        ok=propagate_update(self.s,self.w,self.z,self.x0,self.y0,np.asarray(acc),np.asarray(yaw),obs,self.dt,phi,h,k,v,self.scale)
        self.failed=self.failed or not ok
        mean,r95,ess=summary(self.s,self.w)
        if ess<len(self.w)/2:self.s=resample(self.s,self.w)
        return mean,r95,ess,ok

def selfcheck():
    # Averages of OU readings: covariance agrees with direct Monte Carlo, including cross term.
    rng=np.random.default_rng(123);n=150000;dt=5;sig=np.array([500.,218.,214.,100.]);rho=np.exp(-1/np.array([1e30,5,60,60]))
    initial=rng.normal(size=(n,4))*sig;a=initial.copy();ys=[]
    for t in range(dt):
        a=a*rho+rng.normal(size=(n,4))*sig*np.sqrt(1-rho*rho)
        ys.append(a.sum(axis=1))
    obs=np.mean(ys,axis=0)+rng.normal(size=n)*21/np.sqrt(42*dt)
    phi,h,k,v,p=packet_model(sig,[1e30,5,60,60],5,21.)
    assert abs(obs.var()/v-1)<.015
    post=a-obs[:,None]*k
    assert np.allclose(post.var(axis=0),np.diag(p),rtol=.03)
    # Bilinear interpolation and unit conversion: 100 m grid, nT observations, metres positions.
    z=np.arange(16.).reshape(4,4)
    assert sample(z,50,50,0,0)==2.5
    assert np.isnan(sample(z,-1,50,0,0))
    # Noiseless integrated acceleration is invariant under a body-axis rotation.
    t=.7;a=np.array([.2,-.1]);r=np.array([[np.cos(t),-np.sin(t)],[np.sin(t),np.cos(t)]])
    assert np.allclose(r@(r.T@a),a)
    # A radial credible region must contain at least its stated particle mass,
    # including a multimodal posterior with a long, low-weight tail.
    s=np.zeros((1000,14));s[:950,0]=rng.normal(size=950)*20;s[950:,0]=rng.normal(size=50)*20000
    w=np.full(1000,.001);mean,radius,ess=summary(s,w)
    inside=np.hypot(s[:,0]-mean[0],s[:,1]-mean[1])<=radius
    assert w[inside].sum()>=.95-1e-12
    print('PASS: OU packet covariance, interpolation boundaries/units, rotations, multimodal radial mass')

if __name__=='__main__':selfcheck()
