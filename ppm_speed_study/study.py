"""Reproducible PPM speed experiment. Run with the existing orca .venv Python."""
import os
os.environ.setdefault('OPENBLAS_NUM_THREADS', '1')
os.environ.setdefault('OMP_NUM_THREADS', '1')
from pathlib import Path
import json
import argparse
import time
import numpy as np
import pandas as pd
import rasterio
from scipy.ndimage import gaussian_filter, distance_transform_edt, map_coordinates
from scipy.stats import chi2
from numba import njit
from fl.gsi_sim import GSISpectra, Leveling
from fl.truth import PlaneWaves
from fl.filt import matern32_step, matern32_fit
from fl.aircraft import DRModel

ROOT = Path(__file__).resolve().parent
OLD = Path.home() / 'Projects/orca-magnav-drive/flights'
SOURCE = Path.home() / 'Downloads/MAGNETIC/GRIDS/GEOTIFF/TAIL_TMI_GE.tiff'
SPEEDS = [5., 10., 15., 25., 40., 60.]
# name, period, polarization, recording, white RMS
CASES = [
    ('Lite expected',4.6,3.,1.,.3), ('Lite buffer',4.6,3.,1.,.5),
    ('Toroid 0.5 Hz expected',2.,.9,1.1,4.), ('Toroid 0.5 Hz buffer',2.,.9,1.1,6.),
    ('Toroid 1 Hz best',1.,.45,.55,1.), ('Toroid 1 Hz expected',1.,.45,.55,6.),
    ('Toroid 1 Hz buffer',1.,.45,.55,10.),
    ('Toroid 2 Hz expected',.5,.225,.275,16.), ('Toroid 2 Hz buffer',.5,.225,.275,25.)]
CHECKS = np.array([.5,1,2,3,5,7.5,10.])
QX,QW = np.polynomial.legendre.leggauss(9)
QX,QW = QX/2,QW/2


@njit(cache=True)
def lookup(z,x,y):
    out=np.empty(x.size)
    for k in range(x.size):
        fx=x[k]/.0375; fy=y[k]/.0375
        j=int(np.floor(fx)); i=int(np.floor(fy))
        if i<0 or j<0 or i>=z.shape[0]-1 or j>=z.shape[1]-1:
            out[k]=np.nan
        else:
            a=fx-j; b=fy-i
            out[k]=(1-b)*((1-a)*z[i,j]+a*z[i,j+1])+b*((1-a)*z[i+1,j]+a*z[i+1,j+1])
    return out


def matrices(dt, speed, sig_u, daily=1., tau=600.):
    F=np.eye(6); Q=np.zeros((6,6)); P=np.zeros((6,6))
    P[0,0]=100.**2
    for i,sig,ell in [(1,sig_u,.12725501317634969),(3,2.,.5)]:
        fi,qi,si=matern32_step(sig,ell,speed*.001*dt)
        F[i:i+2,i:i+2]=fi; Q[i:i+2,i:i+2]=qi; P[i:i+2,i:i+2]=si
    a=np.exp(-dt/tau); F[5,5]=a; Q[5,5]=daily**2*(1-a*a); P[5,5]=daily**2
    return F,Q,P


@njit(cache=True)
def track(zmap, fmap, obs, vm, pm, tx,ty,dt, F,Q,P0,white, seed, N, start_sd=.05, q=.01, rough=.001):
    """Same RBPF structure as fl.filt; six field states, no platform harmonics."""
    np.random.seed(seed)
    n=obs.size
    sig0=q/np.sqrt(2*1.25); sigg=.5*sig0
    a=np.exp(-dt/1800.); qg=sigg*np.sqrt(1-a*a)
    centerx=tx[0]+np.random.normal(0,start_sd)
    centery=ty[0]+np.random.normal(0,start_sd)
    x=centerx+np.random.normal(0,start_sd,N); y=centery+np.random.normal(0,start_sd,N)
    b0=np.random.normal(0,sig0,N); s0=np.random.normal(0,sig0,N)
    bg=np.random.normal(0,sigg,N); sg=np.random.normal(0,sigg,N)
    m=np.zeros((N,6)); P=P0.copy(); lw=np.zeros(N)
    rows=np.zeros((n,8)); drx=centerx; dry=centery
    for k in range(n):
        if k:
            for j in range(N):
                bg[j]=a*bg[j]+np.random.normal(0,qg)
                sg[j]=a*sg[j]+np.random.normal(0,qg)
                v=vm[k-1]/(1+s0[j]+sg[j]); h=pm[k-1]-b0[j]-bg[j]
                x[j]+=v*dt*np.sin(h)+np.random.normal(0,.00005*dt)
                y[j]+=v*dt*np.cos(h)+np.random.normal(0,.00005*dt)
            m=m@F.T
            P=F@P@F.T+Q
            drx+=vm[k-1]*dt*np.sin(pm[k-1]); dry+=vm[k-1]*dt*np.cos(pm[k-1])
        wp=np.exp(lw-np.max(lw)); wp/=wp.sum()
        mx=np.sum(wp*x); my=np.sum(wp*y)
        scale=lookup(fmap,np.array([mx]),np.array([my]))[0]
        if not np.isfinite(scale): scale=1.
        H=np.array([1.,scale,0.,1.,0.,1.])
        PH=P@H; S=H@PH+white**2
        pred=lookup(zmap,x,y)+m@H
        e=obs[k]-pred
        for j in range(N):
            if np.isfinite(e[j]):
                lw[j]-=.5*e[j]*e[j]/S
                m[j,:]+=e[j]*PH/S
            else: lw[j]=-1e100
        P-=np.outer(PH,PH)/S
        P=.5*(P+P.T)
        w=np.exp(lw-np.max(lw)); w/=w.sum()
        mx=np.sum(w*x); my=np.sum(w*y)
        rr=np.sqrt((x-mx)**2+(y-my)**2); ix=np.argsort(rr)
        cum=0.; r95=rr[ix[-1]]
        for j in range(N):
            cum+=w[ix[j]]
            if cum>=.95:
                r95=rr[ix[j]];break
        err=np.sqrt((mx-tx[k])**2+(my-ty[k])**2)
        rows[k,:]=np.array([err,r95,1. if err<=r95 else 0.,np.sqrt((drx-tx[k])**2+(dry-ty[k])**2),mx,my,1/np.sum(w*w),scale])
        if 1/np.sum(w*w)<N/2:
            c=np.cumsum(w); c[-1]=1.; ix=np.empty(N,np.int64)
            u=np.random.random()/N; j=0
            for l in range(N):
                while c[j]<u+l/N: j+=1
                ix[l]=j
            x=x[ix]+np.random.normal(0,rough,N); y=y[ix]+np.random.normal(0,rough,N)
            b0=b0[ix];s0=s0[ix];bg=bg[ix];sg=sg[ix];m=m[ix,:];lw[:]=0.
    return rows


@njit(cache=True)
def acquire(zmap, obs,tx,ty, F,Q,P0,white, ox,oy,checks,dist,cell=.05):
    """Exact discrete offset posterior with correlated field errors marginalized."""
    N=ox.size; n=obs.size
    m=np.zeros((N,6)); P=P0.copy(); lw=np.zeros(N); cost=np.zeros(N)
    result=np.full((checks.size,9),np.nan); snaps=np.zeros((checks.size,N))
    H=np.array([1.,1.,0.,1.,0.,1.]); jcheck=0
    for k in range(n):
        if k:
            m=m@F.T;P=F@P@F.T+Q
        PH=P@H; S=H@PH+white**2
        pred=lookup(zmap,tx[k]+ox,ty[k]+oy)+m@H
        e=obs[k]-pred
        for j in range(N):
            if np.isfinite(e[j]):
                v=e[j]*e[j]/S;lw[j]-=.5*v;cost[j]+=v
                m[j,:]+=e[j]*PH/S
            else: lw[j]=-1e100
        P-=np.outer(PH,PH)/S; P=.5*(P+P.T)
        if jcheck<checks.size and (dist[k]>=checks[jcheck] or k==n-1):
            w=np.exp(lw-np.max(lw)); w/=w.sum(); snaps[jcheck,:]=w
            best=np.argmax(w); err=np.sqrt(ox[best]**2+oy[best]**2)
            near=(ox-ox[best])**2+(oy-oy[best])**2<=.2**2
            order=np.argsort(w)[::-1]; cum=np.cumsum(w[order]); count=np.searchsorted(cum,.95)+1
            # A discrete HPD set is counted; continuous truth assigned to its nearest cell.
            truecell=np.argmin(ox**2+oy**2)
            threshold=w[order[min(count-1,N-1)]]
            mx=np.sum(w*ox); my=np.sum(w*oy)
            result[jcheck,:]=np.array([dist[k],err,count*cell**2,np.sum(w[near]),cost[best],k+1,1. if w[truecell]>=threshold else 0.,ox[best],oy[best]])
            jcheck+=1
    return result,snaps


def prepare(nroutes=12):
    f=ROOT/'results/prepared.npz'
    if f.exists(): return
    with rasterio.open(SOURCE) as src:
        z=src.read(1).astype(float)[::-1]
        z[z>1e30]=np.nan
        meta={'source':str(SOURCE),'crs':str(src.crs),'cell_m':37.5,'origin_easting':src.bounds.left+18.75,'origin_northing':src.bounds.bottom+18.75}
    mask=np.isfinite(z)
    gy,gx=np.gradient(np.where(mask,z,0.),.0375)
    # NaNs never enter smoothing; route mask keeps evaluation well inside real data.
    g=gaussian_filter(np.hypot(gx,gy),.5/.0375)
    fmap=np.minimum(np.maximum(g,1.),626.3054022630207)**1.19/632.0378351255926
    clearance=distance_transform_edt(mask)*.0375
    allowed=np.argwhere(clearance>12.)
    rng=np.random.default_rng(20261127)
    # Balance routes over low/middle/high regional texture, with random selection inside each band.
    gvals=g[allowed[:,0],allowed[:,1]]; cuts=np.quantile(gvals,[0,1/3,2/3,1])
    routes=[]; bands=[]
    for rid in range(nroutes):
        band=rid%3
        ix=np.flatnonzero((gvals>=cuts[band])&(gvals<=cuts[band+1]))
        i,j=allowed[rng.choice(ix)]
        angle=rng.uniform(0,2*np.pi)
        u=np.linspace(-5.,5.,6001)
        v=.7*np.sin(2*np.pi*(u+5)/10.)
        x=j*.0375+u*np.cos(angle)-v*np.sin(angle)
        y=i*.0375+u*np.sin(angle)+v*np.cos(angle)
        s=np.r_[0,np.cumsum(np.hypot(np.diff(x),np.diff(y)))]
        ss=np.arange(0.,10.00001,.002)
        routes.append(np.array([ss,np.interp(ss,s,x),np.interp(ss,s,y)]));bands.append(band)
    sp=GSISpectra(json.load(open(OLD/'results/gsi/gsi_info.json')))
    paths=np.array(routes); unmap=[]; level=[]
    for rid, (s,x,y) in enumerate(paths):
        # Independent seeds 2x per route; evaluate each spatial realization once.
        for rep in range(2):
            key=rid*2+rep
            wave=PlaneWaves(np.random.default_rng([7300,key]),lambda k:sp.P_sub(k,.08),M=1024,kmax=400.)
            unmap.append(.4473538267827184*wave(x,y)*lookup(fmap,x,y))
            level.append(Leveling(np.random.default_rng([7400,key]),M=512)(x,y))
    meta.update(routes=nroutes,repetitions=2,gradient_band_cuts_nT_km=cuts.tolist(),sigma_unscaled_nT=44.43546491671945*.4473538267827184,
                unresolved_correlation_m=127.25501317634969)
    np.savez_compressed(f,z=z.astype(np.float32),fmap=fmap.astype(np.float32),paths=paths,bands=bands,unmap=unmap,level=level)
    (ROOT/'results/metadata.json').write_text(json.dumps(meta,indent=2))
    print('Prepared map, 12 routes, 24 spatial truth realizations',flush=True)


def readings(data,rid,rep,speed,case,daily=1.,tau=600.,instant=False):
    name,dt,pol,record,sigma=case
    s,x,y=data['paths'][rid]; v=speed/1000.
    # Include only complete cycles available by the end of the 10 km route.
    avail=np.arange(dt,10./v+1e-9,dt)
    t=avail-dt+pol+record/2;d=t*v
    tx=np.interp(d,s,x);ty=np.interp(d,s,y)
    dq=d[:,None]+v*record*QX[None,:]
    xx=np.interp(dq,s,x); yy=np.interp(dq,s,y)
    m=lookup(data['z'],xx.ravel(),yy.ravel()).reshape(dq.shape)@QW
    k=rid*2+rep
    u=np.interp(dq,s,data['unmap'][k])@QW
    lev=np.interp(dq,s,data['level'][k])@QW
    if instant:
        m=lookup(data['z'],tx,ty);u=np.interp(d,s,data['unmap'][k]);lev=np.interp(d,s,data['level'][k])
    rng=np.random.default_rng([7500,rid,rep,int(speed)])
    a=np.exp(-dt/tau); dv=np.empty(t.size);dv[0]=rng.normal(0,daily)
    for i in range(1,t.size):dv[i]=a*dv[i-1]+rng.normal(0,daily*np.sqrt(1-a*a))
    # Independent reading noise. Fixed family stream pairs expected/buffer realizations.
    family=0 if name.startswith('Lite') else int(round(10/dt))
    noise=np.random.default_rng([7600,rid,rep,int(speed),family]).normal(0,1,t.size)*sigma
    constant=np.random.default_rng([7700,rid,rep]).normal(0,100)
    z=m+u+lev+dv+constant+noise
    # Same slow bias process as earlier flights; cadence changes white aiding noise integration.
    drm=DRModel(.01)
    b,scale=drm.draw(np.random.default_rng([7800,rid,rep,int(speed)]),t)
    dx=np.diff(tx,append=tx[-1]);dy=np.diff(ty,append=ty[-1]);dx[-1]=dx[-2];dy[-1]=dy[-2]
    vm,pm=drm.measure(np.random.default_rng([7900,rid,rep,int(speed)]),np.hypot(dx,dy)/dt,np.arctan2(dx,dy),b,scale)
    return t,d,tx,ty,z,vm,pm


def run_track(data,particles=1536,instant=False):
    rows=[]; traces=[]; total=12*2*len(SPEEDS)*len(CASES);done=0
    for rid in range(12):
        for rep in range(2):
            for speed in SPEEDS:
                for ci,case in enumerate(CASES):
                    t,d,x,y,z,vm,pm=readings(data,rid,rep,speed,case,instant=instant)
                    F,Q,P=matrices(case[1],speed,44.43546491671945*.4473538267827184)
                    a=track(data['z'],data['fmap'],z,vm,pm,x,y,case[1],F,Q,P,case[4],8000+rid*100+rep*10+int(speed),particles)
                    for km in CHECKS:
                        k=min(np.searchsorted(d,km),len(d)-1)
                        rows.append(dict(route=rid,rep=rep,band=int(data['bands'][rid]),speed=speed,case=case[0],km=km,
                            actual_km=d[k],seconds=t[k],readings=k+1,error_m=a[k,0]*1000,r95_m=a[k,1]*1000,covered=a[k,2],dr_error_m=a[k,3]*1000))
                    rows[-1].update(fraction_over_200=float(np.mean(a[:,0]>.2)),max_error_m=float(a[:,0].max()*1000))
                    if speed==25. and rep==0 and rid in [0,1,2] and ci in [0,5,6,7]:
                        take=np.arange(0,len(t),max(1,len(t)//350))
                        for k in take:
                            traces.append(dict(route=rid,case=case[0],km=d[k],seconds=t[k],readings=k+1,error_m=a[k,0]*1000,r95_m=a[k,1]*1000))
                    done+=1
        pd.DataFrame(rows).to_csv(ROOT/'results/tracking.csv',index=False)
        pd.DataFrame(traces).to_csv(ROOT/'results/traces.csv',index=False)
        print(f'Tracking {done}/{total} flights complete',flush=True)


def run_acquire(data,instant=False):
    rows=[];saved={};done=0
    chosen=list(range(12)) # four per gradient band; fixed before outcomes
    main=[0,3,6,8]
    for rid in chosen:
        rng=np.random.default_rng([8100,rid]); cx,cy=rng.uniform(-.5,.5,2)
        xx,yy=np.meshgrid(np.arange(-2.,2.0001,.05)+cx,np.arange(-2.,2.0001,.05)+cy)
        ox,oy=xx.ravel(),yy.ravel()
        # Acquisition uses a regional error amplitude; never a truth-derived amplitude.
        sx,sy=data['paths'][rid][1:]
        cxp,cyp=np.meshgrid(np.linspace(sx.min()-2,sx.max()+2,80),np.linspace(sy.min()-2,sy.max()+2,80))
        scale=float(np.sqrt(np.mean(lookup(data['fmap'],cxp.ravel(),cyp.ravel())**2)))
        for speed in SPEEDS:
            for ci in main:
                case=CASES[ci];t,d,x,y,z,vm,pm=readings(data,rid,0,speed,case,instant=instant)
                F,Q,P=matrices(case[1],speed,44.43546491671945*.4473538267827184*scale)
                for control in [False,True] if speed==25. else [False]:
                    zz=np.random.default_rng([8200,rid,ci]).permutation(z) if control else z
                    a,snaps=acquire(data['z'],zz,x,y,F,Q,P,case[4],ox,oy,CHECKS,d)
                    previous=None;firstfix=None
                    for j,r in enumerate(a):
                        gof=float(chi2.sf(r[4],max(1,r[5]-1)))
                        good=r[3]>=.99 and gof>.001
                        confirmed=good and previous is not None and np.hypot(r[7]-previous[0],r[8]-previous[1])<=.2
                        if confirmed and firstfix is None:firstfix=r[0]
                        rows.append(dict(route=rid,speed=speed,case=case[0],control='shuffled' if control else 'normal',km=CHECKS[j],
                            actual_km=r[0],error_m=r[1]*1000,area95_km2=r[2],mass200=r[3],gof_p=gof,readings=int(r[5]),
                            covered=r[6],declared=bool(confirmed),correct=bool(confirmed and r[1]<=.2),wrong=bool(confirmed and r[1]>.2),
                            first_fix_km=firstfix if firstfix is not None else np.nan))
                        previous=(r[7],r[8]) if good else None
                    if speed==25. and ci in [0,6] and not control:
                        saved[f'r{rid}_c{ci}']=snaps
                        saved[f'r{rid}_ox']=ox;saved[f'r{rid}_oy']=oy
                    done+=1
        pd.DataFrame(rows).to_csv(ROOT/'results/acquisition.csv',index=False)
        np.savez_compressed(ROOT/'results/posteriors.npz',**saved)
        print(f'Acquisition {done}/336 sequences complete',flush=True)


def diagnostics(data):
    rows=[];gamma=.04257747892
    for rid in range(12):
        s,x,y=data['paths'][rid]
        for speed in SPEEDS:
            for case in CASES:
                name,dt,pol,record,sigma=case
                d=np.arange(.1,9.9,.01); t=np.linspace(-record/2,record/2,65)
                dq=d[:,None]+speed*.001*t
                xx=np.interp(dq,s,x);yy=np.interp(dq,s,y)
                field=lookup(data['z'],xx.ravel(),yy.ravel()).reshape(dq.shape)
                field+=np.interp(dq,s,data['unmap'][rid*2])+np.interp(dq,s,data['level'][rid*2])
                avg=np.trapezoid(field,t,axis=1)/record
                mid=field[:,32];end=field[:,-1]
                phase=2*np.pi*gamma*np.cumsum((field[:,1:]+field[:,:-1])*.5*np.diff(t),axis=1)
                tt=t[1:];tt=tt-tt.mean()
                slope=(phase@tt)/(tt@tt)
                residual=phase-slope[:,None]*tt
                coherence=np.abs(np.mean(np.exp(1j*residual),axis=1))
                phasefit=slope/(2*np.pi*gamma)
                # Exponentially early-weighted field proxy diagnoses unknown FID temporal weighting.
                weights=np.exp(-(t+record/2)/(record/2))
                early=np.trapezoid(field*weights,t,axis=1)/np.trapezoid(weights,t)
                rows.append(dict(route=rid,speed=speed,case=name,spacing_m=speed*dt,record_travel_m=speed*record,
                    latency_s=dt-pol-record/2,late_tag_error_m=speed*(dt-pol-record/2),
                    average_minus_mid_rms_nT=float(np.sqrt(np.mean((avg-mid)**2))),
                    end_minus_average_rms_nT=float(np.sqrt(np.mean((end-avg)**2))),
                    phasefit_minus_average_rms_nT=float(np.sqrt(np.mean((phasefit-avg)**2))),
                    early_minus_average_rms_nT=float(np.sqrt(np.mean((early-avg)**2))),
                    coherence_p05=float(np.quantile(coherence,.05)),coherence_below_09=float(np.mean(coherence<.9)),
                    gradient_p99_nT_m=float(np.quantile(np.abs(np.diff(field,axis=1))/(speed*np.diff(t)[0]),.99))))
    pd.DataFrame(rows).to_csv(ROOT/'results/motion.csv',index=False)
    print('Motion and timing diagnostics complete',flush=True)


def sensitivities(data):
    rows=[]
    for rid in range(6):
        for speed in [15.,60.]:
            for ci in [0,6]:
                case=CASES[ci]
                for variant in ['baseline','no base station','instantaneous','more particles','half roughening']:
                    daily,tau=(20.,1800.) if variant=='no base station' else (1.,600.)
                    t,d,x,y,z,vm,pm=readings(data,rid,0,speed,case,daily,tau,instant=variant=='instantaneous')
                    F,Q,P=matrices(case[1],speed,44.43546491671945*.4473538267827184,daily,tau)
                    a=track(data['z'],data['fmap'],z,vm,pm,x,y,case[1],F,Q,P,case[4],8000+rid*100+int(speed),
                            4096 if variant=='more particles' else 1536,rough=.0005 if variant=='half roughening' else .001)
                    rows.append(dict(route=rid,speed=speed,case=case[0],variant=variant,error_m=a[-1,0]*1000,r95_m=a[-1,1]*1000,
                                covered=a[-1,2],fraction_over_200=float(np.mean(a[:,0]>.2))))
    pd.DataFrame(rows).to_csv(ROOT/'results/sensitivity.csv',index=False)
    print('Sensitivity checks complete',flush=True)


def self_check():
    # Interpolation and spatial units; Matern stationary covariance; averaging a linear field.
    grid=np.arange(36,dtype=float).reshape(6,6)
    assert np.allclose(lookup(grid,np.array([.0375,.05625]),np.array([.0375,.05625])),[7,10.5])
    F,Q,P=matrices(4.6,25,20)
    assert np.allclose((F@P@F.T+Q)[1:5,1:5],P[1:5,1:5])
    assert np.linalg.eigvalsh(Q).min()>-1e-8
    assert np.isclose(QW.sum(),1) and abs(QW@QX)<1e-15
    assert all(c[2]+c[3]<=c[1]+1e-12 for c in CASES)
    assert np.isclose(60*4.6,276)
    # Static candidate likelihood must agree with direct Gaussian marginalization.
    H=np.array([1.,1.,0.,1.,0.,1.]);steps=8;A=np.zeros((steps,steps))
    for i in range(steps):
        for j in range(steps):A[i,j]=H@np.linalg.matrix_power(F,abs(i-j))@P@H
    A+=np.eye(steps)*.5**2
    y=np.arange(steps)*.2; p=P.copy();m=np.zeros(6);cost=0.;logdet=0.
    for k in range(steps):
        if k:m=F@m;p=F@p@F.T+Q
        ph=p@H;ss=H@ph+.25;e=y[k]-H@m;cost+=e*e/ss;logdet+=np.log(ss)
        m+=ph*e/ss;p-=np.outer(ph,ph)/ss
    assert np.isclose(cost,y@np.linalg.solve(A,y),rtol=1e-6)
    assert np.isclose(logdet,np.linalg.slogdet(A)[1],rtol=1e-6)
    got,weights=acquire(np.zeros((6,6),np.float32),y,np.full(steps,.075),np.full(steps,.075),F,Q,P,.5,
        np.array([0.,.01]),np.array([0.,.01]),np.array([.7]),np.arange(steps)*.1)
    assert np.isclose(got[0,4],cost,rtol=1e-6)
    assert np.allclose(weights[0],[.5,.5])
    print('Self-checks passed',flush=True)


if __name__=='__main__':
    ap=argparse.ArgumentParser();ap.add_argument('--stage',choices=['prepare','track','acquire','diagnostics','sensitivity','all','check'],default='all')
    args=ap.parse_args();self_check()
    if args.stage=='check':raise SystemExit
    prepare()
    with np.load(ROOT/'results/prepared.npz') as archive:
        data={k:archive[k] for k in archive.files}
    if args.stage in ['track','all']:run_track(data)
    if args.stage in ['acquire','all']:run_acquire(data)
    if args.stage in ['diagnostics','all']:diagnostics(data)
    if args.stage in ['sensitivity','all']:sensitivities(data)
