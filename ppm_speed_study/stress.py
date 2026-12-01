"""100-trial PPM stress study. Preserve original outputs; resume by trial shard."""
import os
os.environ.setdefault('OPENBLAS_NUM_THREADS','1');os.environ.setdefault('OMP_NUM_THREADS','1')
from pathlib import Path
from functools import lru_cache
import argparse,json,time
import numpy as np
import pandas as pd
from scipy.signal import find_peaks
from scipy.stats import chi2
import study as s
from stress_kernel import filter_track,grid_search

BASE=Path(__file__).resolve().parent;ROOT=BASE/'stress'
CASES=[s.CASES[i] for i in [1,3,6,8]]
SCENARIOS=['nominal','drop10','drop30','turn_blackout','rotation5','rotation20','field_x2','outliers10','gradient072','no_base','set2','combined']

def save_trial(rows,out):
    temporary=out.with_suffix('.partial');pd.DataFrame(rows).to_csv(temporary,index=False);temporary.replace(out)

def load_data():
    with np.load(BASE/'results/prepared.npz') as a:d={k:a[k] for k in a.files}
    with np.load(ROOT/'fields.npz') as a:d.update({k:a[k] for k in a.files})
    return d

def prepare():
    ROOT.mkdir(exist_ok=True)
    for f in ['tracking','acquisition','stops','figures','results']:(ROOT/f).mkdir(exist_ok=True)
    if (ROOT/'fields.npz').exists():return
    with np.load(BASE/'results/prepared.npz') as a:d={k:a[k] for k in a.files}
    f119=d['fmap'].astype(float);mask=np.isfinite(d['z']);raw=np.maximum(f119*632.0378351255926,1e-12)**(.72/1.19)
    norm=np.sqrt(np.mean(raw[mask]**2)/np.mean(f119[mask]**2));f072=raw/norm
    fpaths=[];newfpaths=[];turns=[]
    for ss,x,y in d['paths']:
        fpaths.append(s.lookup(d['fmap'],x,y));newfpaths.append(s.lookup(f072,x,y))
        psi=np.unwrap(np.arctan2(np.gradient(x),np.gradient(y)));curv=np.abs(np.gradient(psi,ss))
        peaks,_=find_peaks(curv,distance=500)
        best=sorted(peaks,key=lambda i:curv[i],reverse=True)[:2]
        assert len(best)==2;turns.append(sorted(ss[best]))
    sp=s.GSISpectra(json.load(open(s.OLD/'results/gsi/gsi_info.json')));u=[];lev=[];manifest=[]
    for trial in range(100):
        rid=trial%12;rep=trial//12;ss,x,y=d['paths'][rid]
        if rep<2:
            ub=d['unmap'][rid*2+rep]/fpaths[rid];ll=d['level'][rid*2+rep]
        else:
            wave=s.PlaneWaves(np.random.default_rng([7300,rid,rep,2026]),lambda k:sp.P_sub(k,.08),M=1024,kmax=400.)
            ub=.4473538267827184*wave(x,y);ll=s.Leveling(np.random.default_rng([7400,rid,rep,2026]),M=512)(x,y)
        u.append(ub);lev.append(ll);manifest.append(dict(trial=trial,route=rid,rep=rep))
    np.savez_compressed(ROOT/'fields.npz',u_base=np.asarray(u),lev=np.asarray(lev),fpaths=fpaths,f072paths=newfpaths,turns=turns)
    pd.DataFrame(manifest).to_csv(ROOT/'results/trials.csv',index=False)
    print('Prepared 100 paired spatial fields on the original 12 routes',flush=True)

def ou(innov,a):
    out=np.empty(len(innov));out[0]=innov[0]
    for i in range(1,len(out)):out[i]=a*out[i-1]+np.sqrt(1-a*a)*innov[i]
    return out

@lru_cache(maxsize=128)
def schedule(speed,ci,mode='moving'):
    case=CASES[ci];T,P,R=case[1:4];budget=10000/speed
    if mode in ['moving','accelerated']:
        avail=np.arange(T,budget+1e-9,T);tt=avail-T+P+R/2
        if mode=='moving':seg=np.array([[0.,budget,0.,speed,0.]])
        else:
            ta=speed/2.;seg=np.array([[0.,ta,0.,0.,2.],[ta,budget,speed*speed/4,speed,0.]])
        peak=speed
    else:
        spacing=200. if mode=='stop200' else speed*T
        segs=[];tt=[];avail=[];clock=0.;distance=0.;peak=0.;acc=2.
        while clock<budget and distance<10000-1e-9:
            segs.append([clock,clock+T,distance,0.,0.])
            if clock+T<=budget+1e-9:tt.append(clock+P+R/2);avail.append(clock+T)
            clock+=T
            if clock>=budget:break
            ds=min(spacing,10000-distance);vp=min(speed,np.sqrt(acc*ds));ta=vp/acc;tc=max(0.,(ds-vp*vp/acc)/vp)
            peak=max(peak,vp)
            segs.append([clock,clock+ta,distance,0.,acc]);clock+=ta;distance+=.5*acc*ta*ta
            if tc>0:segs.append([clock,clock+tc,distance,vp,0.]);clock+=tc;distance+=vp*tc
            segs.append([clock,clock+ta,distance,vp,-acc]);clock+=ta;distance+=vp*ta-.5*acc*ta*ta
        seg=np.asarray(segs);tt=np.asarray(tt);avail=np.asarray(avail)
    t=np.r_[0.,tt,budget];availability=np.r_[0.,avail,budget];attempt=np.r_[False,np.ones(len(tt),bool),False]
    def pos(q):
        q=np.asarray(q);j=np.clip(np.searchsorted(seg[:,1],q,side='right'),0,len(seg)-1);dt=q-seg[j,0]
        return np.clip((seg[j,2]+seg[j,3]*dt+.5*seg[j,4]*dt**2)/1000,0,10)
    dist=pos(t);da=pos(availability)
    ix=np.unique(np.r_[np.minimum(np.searchsorted(dist,s.CHECKS),len(t)-1),len(t)-2,len(t)-1]).astype(int)
    labels={}
    for checkpoint in s.CHECKS:
        k=int(min(np.searchsorted(dist,checkpoint),len(t)-1));labels.setdefault(k,f'{checkpoint:g}km')
    labels[len(t)-2]='last_attempt';labels[len(t)-1]='mission_end'
    Fs=[];Qs=[];_,_,P0=s.matrices(1.,1.,19.878375275363673)
    for k in range(len(t)):
        dt=t[k]-t[k-1] if k else 0.;dd=dist[k]-dist[k-1] if k else 0.
        F,Q,_=s.matrices(dt,1000*dd/max(dt,1e-12),19.878375275363673);Fs.append(F);Qs.append(Q)
    return dict(t=t,avail=availability,attempt=attempt,dist=dist,da=da,segments=seg,Fs=np.asarray(Fs),Qs=np.asarray(Qs),P0=P0,ix=ix,labels=labels,budget=budget,peak=peak)

def position_time(sch,q):
    q=np.asarray(q);seg=sch['segments'];j=np.clip(np.searchsorted(seg[:,1],q,side='right'),0,len(seg)-1);dt=q-seg[j,0]
    return np.clip((seg[j,2]+seg[j,3]*dt+.5*seg[j,4]*dt*dt)/1000,0,10)

def common(d,trial,speed,mode,ci):
    rid=trial%12;rep=trial//12;ss,x,y=d['paths'][rid];sch=schedule(speed,ci,mode)
    tg=np.r_[np.arange(0,sch['budget'],1.),sch['budget']]
    sg=position_time(sch,tg);xx=np.interp(sg,ss,x);yy=np.interp(sg,ss,y)
    dx=np.diff(xx);dy=np.diff(yy);dt=np.diff(tg)
    rng=np.random.default_rng([7800,rid,rep,int(speed)]);innov=rng.normal(size=(6,len(tg)));b0=innov[0,0];sc0=innov[1,0]
    bnom=.006324555320336759*b0+.00316227766016838*ou(innov[2],np.exp(-1/1800.))
    snom=.006324555320336759*sc0+.00316227766016838*ou(innov[3],np.exp(-1/1800.))
    bset=np.radians(2)*b0+np.radians(1)*ou(innov[2],np.exp(-1/300.));sset=np.full(len(tg),.02*sc0)
    dr=[]
    for b,sc,noise in [(bnom,snom,.00005),(bset,sset,.0003)]:
        cs=np.cos(b[:-1]);sn=np.sin(b[:-1]);scale=1+sc[:-1]
        ndx=scale*(cs*dx+sn*dy)+noise*innov[4,:-1]*np.sqrt(dt)
        ndy=scale*(-sn*dx+cs*dy)+noise*innov[5,:-1]*np.sqrt(dt)
        # Add common 0.2-degree white heading error at the 1 Hz aiding rate.
        wh=np.random.default_rng([7900,rid,rep,int(speed)]).normal(0,np.radians(.2),len(dx));c=np.cos(wh);sine=np.sin(wh)
        adx=c*ndx+sine*ndy;ady=-sine*ndx+c*ndy
        dr.append((np.r_[0,np.cumsum(adx)],np.r_[0,np.cumsum(ady)]))
    daily_i=np.random.default_rng([7500,rid,rep,int(speed)]).normal(size=len(tg))
    day=ou(daily_i,np.exp(-1/600.));nobase=20*ou(daily_i,np.exp(-1/1800.))
    rot_i=np.random.default_rng([9300,rid,rep,int(speed)]).normal(size=(2,len(tg)))
    roll=ou(rot_i[0],np.exp(-1/2));yaw=ou(rot_i[1],np.exp(-1/2))
    return sch,tg,dr,day,nobase,roll,yaw

def observations(d,trial,speed,ci,mode='moving'):
    case=CASES[ci];rid=trial%12;rep=trial//12;ss,x,y=d['paths'][rid]
    sch,tg,dr,day,nobase,roll,yaw=common(d,trial,speed,mode,ci);t=sch['t'];ds=sch['dist']
    qt=t[:,None]+case[3]*s.QX[None,:]
    if mode in ['moving','accelerated']:qs=position_time(sch,qt)
    else:qs=np.broadcast_to(ds[:,None],qt.shape)
    qx=np.interp(qs,ss,x);qy=np.interp(qs,ss,y);mapavg=s.lookup(d['z'],qx.ravel(),qy.ravel()).reshape(qs.shape)@s.QW
    ub=np.interp(qs,ss,d['u_base'][trial]);up=(ub*np.interp(qs,ss,d['fpaths'][rid]))@s.QW
    u072=(ub*np.interp(qs,ss,d['f072paths'][rid]))@s.QW;lev=np.interp(qs,ss,d['lev'][trial])@s.QW
    c0=np.random.default_rng([7700,rid,rep]).normal(0,100.)
    family=0 if ci==0 else int(round(10/case[1]));eps=np.zeros(len(t))
    eps[sch['attempt']]=np.random.default_rng([7600,rid,rep,int(speed),family]).normal(0,case[4],int(sch['attempt'].sum()))
    base=mapavg+up+lev+np.interp(t,tg,day)+c0+eps
    point=s.lookup(d['z'],np.interp(ds,ss,x),np.interp(ds,ss,y))+np.interp(ds,ss,d['u_base'][trial])*np.interp(ds,ss,d['fpaths'][rid])+np.interp(ds,ss,d['lev'][trial])+np.interp(t,tg,day)+c0+eps
    drop=np.random.default_rng([9100,rid,rep,int(speed),ci]).random(len(t))
    out_rng=np.random.default_rng([9200,rid,rep,int(speed),ci]);outmask=out_rng.random(len(t))<.1;out=outmask*out_rng.standard_t(3,len(t))*100.
    psi=np.unwrap(np.arctan2(np.gradient(x),np.gradient(y)));heading=np.interp(qs,ss,psi)
    curve_yaw=np.interp(qs,ss,np.degrees(np.gradient(psi,ss)))*speed*.001 if mode=='moving' else 0.
    incl=np.radians(30.)
    rotunit=(np.interp(qt,tg,roll)*np.cos(incl)*np.cos(heading)+np.interp(qt,tg,yaw)*np.sin(incl))@s.QW/15.3
    rotgeom=(curve_yaw*np.sin(incl))@s.QW/15.3 if mode=='moving' else np.zeros(len(t))
    tx=np.interp(ds,ss,x);ty=np.interp(ds,ss,y);xa=np.interp(sch['da'],ss,x);ya=np.interp(sch['da'],ss,y)
    drs=[]
    for dx,dy in dr:
        drs.append((np.interp(t,tg,dx),np.interp(t,tg,dy),np.interp(sch['avail'],tg,dx),np.interp(sch['avail'],tg,dy)))
    turnmask=np.zeros(len(t),bool)
    for center in d['turns'][rid]:turnmask|=abs(ds-center)<=.25
    return dict(sch=sch,base=base,point=point,up=up,u072=u072,nobase=np.interp(t,tg,nobase-day),out=out,
        drop=drop,turnmask=turnmask,rotunit=rotunit,rotgeom=rotgeom,tx=tx,ty=ty,xa=xa,ya=ya,dr=drs)

def scenario_input(o,name):
    z=o['base'].copy();valid=o['sch']['attempt'].copy();grade=0
    if name=='drop10':valid &=o['drop']>=.1
    if name in ['drop30','combined','set2_drop30']:valid &=o['drop']>=.3
    if name=='turn_blackout':valid &=~o['turnmask']
    if name=='rotation5':z+=5*o['rotunit']+o['rotgeom']
    if name in ['rotation20','combined']:z+=20*o['rotunit']+o['rotgeom']
    if name in ['field_x2','combined']:z+=o['up']
    if name in ['outliers10','combined']:z+=o['out']
    if name=='gradient072':z+=o['u072']-o['up']
    if name in ['no_base','combined']:z+=o['nobase']
    if name in ['set2','combined','set2_drop30']:grade=1
    if name=='stationary':z=o['point'].copy()
    return z,valid,grade

def tracking(d,shard,nshards=3,N=1536,names=None,outdir='tracking'):
    names=SCENARIOS+['stationary'] if names is None else names
    (ROOT/outdir).mkdir(exist_ok=True)
    done=0;start=time.monotonic()
    for trial in range(shard,100,nshards):
        out=ROOT/outdir/f'trial_{trial:03d}.csv'
        if out.exists():continue
        rows=[]
        for speed in s.SPEEDS:
            for ci,case in enumerate(CASES):
                o=observations(d,trial,speed,ci);sch=o['sch']
                for name in names:
                    z,valid,grade=scenario_input(o,name);drx,dry,da_x,da_y=o['dr'][grade]
                    params=np.array([.00632455532,.00316227766,.00632455532,.00316227766,1800.,np.sqrt(.05**2+(speed*np.radians(.2))**2/2)]) if grade==0 else np.array([np.radians(2),np.radians(1),.02,0.,300.,np.sqrt(.3**2+(speed*np.radians(.2))**2/2)])
                    a=filter_track(d['z'],d['fmap'],z,valid,sch['t'],sch['dist'],o['tx'],o['ty'],drx,dry,sch['Fs'],sch['Qs'],sch['P0'],case[4],params,8000+100*(trial%12)+10*(trial//12)+int(speed),N,sch['ix'])
                    for j,k in enumerate(sch['ix']):
                        rr=a[j];b,sc=rr[12:14];dx=da_x[k]-drx[k];dy=da_y[k]-dry[k]
                        ex=rr[6]+(dx*np.cos(b)-dy*np.sin(b))/(1+sc);ey=rr[7]+(dx*np.sin(b)+dy*np.cos(b))/(1+sc)
                        availerror=np.hypot(ex-o['xa'][k],ey-o['ya'][k])*1000
                        # Reading-epoch DR error includes the same sampled 50 m start offset;
                        # recover its direction using the kernel's common seed before any draws.
                        init_rng=np.random.RandomState(8000+100*(trial%12)+10*(trial//12)+int(speed));offset=init_rng.normal(0,.05,2)
                        dravail=np.hypot(o['tx'][0]+offset[0]+da_x[k]-drx[0]-o['xa'][k],o['ty'][0]+offset[1]+da_y[k]-dry[0]-o['ya'][k])*1000
                        good_dist=sch['dist'][:k+1][valid[:k+1]];gaps=np.diff(np.r_[0.,good_dist,sch['dist'][k]])
                        rows.append(dict(trial=trial,route=trial%12,rep=trial//12,speed=speed,case=case[0],scenario=name,score=sch['labels'][int(k)],
                            time_s=rr[0],distance_km=rr[1],error_m=rr[2],r95_m=rr[3],covered=rr[4],dr_error_m=rr[5],availability_error_m=availerror,dr_availability_error_m=dravail,
                            valid_readings=int(rr[8]),attempted_readings=int(sch['attempt'][:k+1].sum()),max_error_m=rr[10],fraction_time_over200=rr[11],particles=N,
                            max_reading_gap_m=float(gaps.max()*1000),valid_readings_per_km=rr[8]/max(sch['dist'][k],1e-9)))
        save_trial(rows,out);done+=1
        print(f'Tracking shard {shard}: trial {trial} saved, {done*len(names)*24} flights complete, {time.monotonic()-start:.0f}s',flush=True)

def stops(d,N=1536,modes=None,outdir='stops',shard=0,nshards=1):
    modes=['stop200','stop_original'] if modes is None else modes
    (ROOT/outdir).mkdir(exist_ok=True)
    for trial in range(shard,100,nshards):
        out=ROOT/outdir/f'trial_{trial:03d}.csv'
        if out.exists():continue
        rows=[]
        for speed in s.SPEEDS:
            for ci,case in enumerate(CASES):
                for mode in modes:
                    o=observations(d,trial,speed,ci,mode);sch=o['sch'];z,valid,grade=scenario_input(o,'nominal');drx,dry,da_x,da_y=o['dr'][0]
                    params=np.array([.00632455532,.00316227766,.00632455532,.00316227766,1800.,np.sqrt(.05**2+(speed*np.radians(.2))**2/2)])
                    ix=np.array([len(sch['t'])-1]);a=filter_track(d['z'],d['fmap'],z,valid,sch['t'],sch['dist'],o['tx'],o['ty'],drx,dry,sch['Fs'],sch['Qs'],sch['P0'],case[4],params,8000+100*(trial%12)+10*(trial//12)+int(speed),N,ix)[0]
                    rows.append(dict(trial=trial,route=trial%12,speed=speed,case=case[0],mode=mode,time_s=a[0],distance_km=a[1],error_m=a[2],r95_m=a[3],covered=a[4],dr_error_m=a[5],valid_readings=a[8],peak_speed_m_s=sch['peak'],max_error_m=a[10],fraction_time_over200=a[11]))
        save_trial(rows,out)
        print(f'Stop/control trial {trial}: {24*len(modes)} missions saved',flush=True)

def acquisition(d,Ncell=401,shard=0,nshards=1):
    cell=20/(Ncell-1);speed=25.
    for trial in range(shard,100,nshards):
        out=ROOT/'acquisition'/f'trial_{trial:03d}.csv'
        if out.exists():continue
        rows=[];rng=np.random.default_rng([8100,trial%12,trial//12,2026]);inside=rng.uniform(-8,8,2);outside=np.array([rng.choice([-12.,12.]),rng.uniform(-5,5)])
        for ci,case in enumerate(CASES):
            o=observations(d,trial,speed,ci);sch=o['sch'];valid=sch['attempt'];z=o['base'];ix=sch['ix']
            for grade in [0,1]:
                drx,dry,_,_=o['dr'][grade];px=o['tx'][0]+drx-drx[0];py=o['ty'][0]+dry-dry[0]
                for prior,center in [('inside',inside),('outside',outside)]:
                    xx,yy=np.meshgrid(np.linspace(-10,10,Ncell)+center[0],np.linspace(-10,10,Ncell)+center[1]);ox=xx.ravel();oy=yy.ravel()
                    gx,gy=np.meshgrid(np.linspace(px.min()+ox.min(),px.max()+ox.max(),80),np.linspace(py.min()+oy.min(),py.max()+oy.max(),80));fs=s.lookup(d['fmap'],gx.ravel(),gy.ravel());coverage=s.lookup(d['z'],gx.ravel(),gy.ravel());ok=np.isfinite(fs)&np.isfinite(coverage);scale=np.sqrt(np.mean(fs[ok]**2)) if ok.any() else 1.
                    a=grid_search(d['z'],z,valid,px,py,o['tx'],o['ty'],sch['Fs'],sch['Qs'],sch['P0'],case[4],ox,oy,scale,ix,cell)
                    prev=None
                    for j,k in enumerate(ix):
                        rr=a[j];p=float(chi2.sf(rr[3],max(1,rr[4]-1))) if np.isfinite(rr[3]) else 0.;good=rr[2]>=.99 and p>.001
                        agree=prev is not None and np.hypot(rr[10]-prev[0],rr[11]-prev[1])<=.2 and sch['dist'][k]-prev[2]>=.499
                        fixed=bool(good and agree)
                        rows.append(dict(trial=trial,route=trial%12,speed=speed,case=case[0],aiding='set2' if grade else 'nominal',prior=prior,score=sch['labels'][int(k)],distance_km=sch['dist'][k],error_m=rr[0],area95_km2=rr[1],mass200=rr[2],gof_p=p,valid_readings=rr[4],covered=rr[5],boundary_mass=rr[8],valid_prior_area_km2=rr[9],declared=fixed,correct=bool(fixed and rr[0]<=200),wrong=bool(fixed and rr[0]>200),cell_m=cell*1000))
                        # Do not let the last-attempt/deadline pair replace the preceding spatial checkpoint.
                        if sch['labels'][int(k)] not in ['last_attempt','mission_end']:prev=(rr[10],rr[11],sch['dist'][k]) if good else None
                    
        save_trial(rows,out);print(f'Regional acquisition trial {trial}: 16 sequences saved',flush=True)

if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('stage',choices=['prepare','track','drop2','stops','continuous','acquire']);p.add_argument('--shard',type=int,default=0);p.add_argument('--shards',type=int);args=p.parse_args()
    if args.shards is None:args.shards=3 if args.stage in ['track','drop2'] else 1
    prepare()
    if args.stage=='prepare':raise SystemExit
    data=load_data()
    if args.stage=='track':tracking(data,args.shard,args.shards)
    if args.stage=='drop2':tracking(data,args.shard,args.shards,names=['set2_drop30'],outdir='tracking_set2_dropout')
    if args.stage=='stops':stops(data)
    if args.stage=='continuous':stops(data,modes=['accelerated'],outdir='continuous_kinematic',shard=args.shard,nshards=args.shards)
    if args.stage=='acquire':acquisition(data,shard=args.shard,nshards=args.shards)
