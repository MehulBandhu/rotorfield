"""Revised navigation experiments. Original outputs are read-only inputs."""
import os
os.environ.setdefault('OPENBLAS_NUM_THREADS','1');os.environ.setdefault('OMP_NUM_THREADS','1')
from pathlib import Path
import argparse,json,time,hashlib
import numpy as np
import pandas as pd
from scipy.ndimage import distance_transform_edt,gaussian_filter
import stress as q
import study as s
from continuous_kernel import navigate
P=Path(__file__).resolve().parent;R=P/'realistic_navigation'
PARAM=np.array([np.radians(2),np.radians(1),.02,.35])
COL=['time_s','x_km','y_km','r95_km','p200','ess','used','heading_rad','scale','heading_sd','scale_sd','offset_nt','spatial_nt','updated','aided_step_km','predictive_nis','inlier_probability']

def run_filter(d,sch,drx,dry,z,valid,ci,prior,N,seed):
    # Current state lives at availability time; all displacements below are already available.
    ta=sch['avail'];tm=sch['t'];delta=np.column_stack([np.r_[0,np.diff(drx[2])],np.r_[0,np.diff(dry[2])]])
    lag=np.column_stack([drx[2]-drx[1],dry[2]-dry[1]])
    span=np.column_stack([drx[3]-drx[0],dry[3]-dry[0]])
    white=np.full(len(z),q.CASES[ci][4]);params=PARAM.copy();speed=10000/max(ta[-1],1);params[3]=np.sqrt(.3**2+(speed*np.radians(.2))**2/2)
    out=navigate(d['z'],d['fmap'],ta,delta,lag,span,z,valid,white,np.asarray(prior),params,seed,N)
    return pd.DataFrame(out,columns=COL)

def pack_dr(tg,dx,dy,sch,ci):
    mid=sch['t'];a=sch['avail'];half=q.CASES[ci][3]/2
    times=[np.maximum(0,mid-half),mid,a,np.minimum(a,mid+half)]
    known=np.clip(np.searchsorted(tg,a,side='right')-1,0,len(tg)-1)
    def causal(v,tt):
        ans=np.interp(tt,tg,v);late=tt>tg[known];old=np.maximum(known-1,0)
        rate=(v[known]-v[old])/np.maximum(tg[known]-tg[old],1e-9)
        ans[late]=v[known[late]]+(tt[late]-tg[known[late]])*rate[late]
        return ans
    return tuple([causal(v,tt) for tt in times] for v in [dx,dy])

def score(f,tx,ty,drx,dry,prior,truth0,meta):
    f['true_x_km']=tx;f['true_y_km']=ty;f['error_m']=np.hypot(f.x_km-tx,f.y_km-ty)*1000;f['r95_m']=f.r95_km*1000
    f['covered']=f.error_m<=f.r95_m
    f['dr_error_m']=np.hypot(prior[0]+drx-drx[0]-tx,prior[1]+dry-dry[0]-ty)*1000
    f['distance_km']=f.time_s*meta['speed']*.001
    good=f.p200.ge(.99)&f.r95_m.le(200)&f.updated.eq(1)
    # Persist for >=20 seconds of available valid observations, no truth-based acceptance.
    start=None;fixed=[]
    for t,g,u in zip(f.time_s,good,f.updated):
        if u:
            if g and start is None:start=t
            if not g:start=None
        fixed.append(start is not None and t-start>=20)
    f['declared']=fixed;f['wrong_fix']=f.declared&f.error_m.gt(200)
    for k,v in meta.items():f[k]=v
    return f

def paired(d):
    rows=[]
    for ci in [0,2]:
        o=q.observations(d,0,25,ci);sch=o['sch'];_,tg,dr,*_=q.common(d,0,25.,'moving',ci)
        rng=np.random.default_rng([8100,0,0,2026]);center=rng.uniform(-8,8,2)
        prior=[o['tx'][0]+center[0],o['ty'][0]+center[1],10.]
        dx,dy=dr[1];packed=pack_dr(tg,dx,dy,sch,ci)
        for N in [32768,65536,131072]:
            path=R/'results'/f'paired_c{ci}_n{N}.csv'
            if path.exists():continue
            start=time.monotonic();f=run_filter(d,sch,*packed,o['base'],sch['attempt'],ci,prior,N,120001)
            f=score(f,o['xa'],o['ya'],packed[0][2],packed[1][2],prior,[o['tx'][0],o['ty'][0]],dict(trial=0,case=q.CASES[ci][0],speed=25,particles=N,scenario='original_paired',mode='regional',route=0))
            f.to_csv(path,index=False);print(path.name,'error',f.error_m.iloc[-1],f'({time.monotonic()-start:.1f}s)',flush=True)
    for p in sorted((R/'results').glob('paired_c*.csv')):rows.append(pd.read_csv(p).iloc[-1])
    pd.DataFrame(rows).to_csv(R/'results/paired_summary.csv',index=False)

def prepare(d):
    path=R/'routes.npz'
    if path.exists():return
    z=d['z'];mask=np.isfinite(z);clear=distance_transform_edt(mask)*.0375
    # Fixed spatial gradient strata and clearance; no navigation output is consulted.
    gy,gx=np.gradient(np.nan_to_num(z),.0375);grad=gaussian_filter(np.hypot(gx,gy),.5/.0375)
    allowed=np.argwhere(clear>15);gg=grad[allowed[:,0],allowed[:,1]];cuts=np.quantile(gg,[0,1/3,2/3,1]);rng=np.random.default_rng(2026112801)
    routes=[];manifest=[];dev=[]
    for rid in range(120):
        family=rid%4;band=rid%3
        eligible=allowed[(gg>=cuts[band])&(gg<=cuts[band+1])]
        for attempt in range(10000):
            iy,ix=eligible[rng.integers(len(eligible))];cx,cy=ix*.0375,iy*.0375
            if rid>=20 and min(np.hypot(cx-u,cy-v) for u,v in dev)<8:continue
            theta=rng.uniform(0,2*np.pi);u=np.linspace(-6,6,12001)
            if family==0:v=np.zeros_like(u)
            elif family==1:v=.7*np.sin(2*np.pi*(u+6)/12)
            elif family==2:v=.9*np.sin(4*np.pi*(u+6)/12)
            else:v=.65*np.sin(2*np.pi*(u+6)/12)+.3*np.sin(6*np.pi*(u+6)/12)
            x=cx+u*np.cos(theta)-v*np.sin(theta);y=cy+u*np.sin(theta)+v*np.cos(theta);ss=np.r_[0,np.cumsum(np.hypot(np.diff(x),np.diff(y)))];ds=np.linspace(0,10,5001)
            xx=np.interp(ds,ss,x);yy=np.interp(ds,ss,y)
            if np.isfinite(s.lookup(z,xx,yy)).all():break
        else:raise RuntimeError('Route eligibility exhausted')
        if rid<20:dev.append((cx,cy))
        routes.append([ds,xx,yy]);manifest.append(dict(route=rid,split='development' if rid<20 else 'evaluation',family=family,gradient_band=band,center_x_km=cx,center_y_km=cy,theta=theta,cluster=f'{int(cx//30)}_{int(cy//30)}'))
    np.savez_compressed(path,paths=np.array(routes));pd.DataFrame(manifest).to_csv(R/'results/route_manifest.csv',index=False)
    # Truth fields are independent of original fields and use a different spatial generator from the filter.
    from fl.gsi_sim import GSISpectra,Leveling
    from fl.truth import PlaneWaves
    spectra=GSISpectra(json.load(open(s.OLD/'gsi_results/stratified/gsi_info.json'))) if (s.OLD/'gsi_results/stratified/gsi_info.json').exists() else GSISpectra(json.load(open(s.OLD/'results/gsi/gsi_info.json')))
    ub=[];lv=[];fp=[];f072=[]
    for rid,(ds,x,y) in enumerate(routes):
        wave=PlaneWaves(np.random.default_rng([20261128,rid,11]),lambda k:spectra.P_sub(k,.08),M=512,kmax=400.)
        ub.append(.4473538267827184*wave(x,y));lv.append(Leveling(np.random.default_rng([20261128,rid,12]),M=256)(x,y));f=s.lookup(d['fmap'],x,y);fp.append(f)
        # Match the old study's relative exponent, normalized at f=1; deliberately different truth law in mismatch.
        g=(np.maximum(f,1e-6)*632.0378351255926)**(1/1.19);f072.append(g**.72/(632.0378351255926**(.72/1.19)))
    np.savez_compressed(R/'truth_fields.npz',u_base=np.array(ub),lev=np.array(lv),fpaths=np.array(fp),f072paths=np.array(f072))
    config={'frozen_before_evaluation':True,'route_seed':2026112801,'evaluation_routes':100,'development_routes':20,'tracking_particles':4096,'regional_particles':65536,'motion_parameters':PARAM.tolist(),'white_noise_nt':[c[4] for c in q.CASES],'likelihood_outlier_fraction':.02,'likelihood_outlier_sd_nt':250,'field_correlation_km':.12725501317634969,'field_sd_nt_at_unit_scale':20,'platform_interference':False,'source_sha256':{p.name:hashlib.sha256(p.read_bytes()).hexdigest() for p in [P/'continuous_kernel.py',P/'continuous_study.py',R/'METHOD.md']}}
    (R/'results/frozen_config.json').write_text(json.dumps(config,indent=2));print('Prepared 120 independent routes and truth fields',flush=True)

def heldout(d,split='evaluation',regional=False,shard=0,shards=1):
    prepare(d);routes=np.load(R/'routes.npz')['paths'];a=dict(np.load(R/'truth_fields.npz'));new={**d,**a,'paths':routes,'turns':np.zeros((120,2))}
    # Reuse observation factory with trial->route identity and independent seeds via a local adapter.
    folder=R/('regional' if regional else 'tracking');folder.mkdir(exist_ok=True)
    first,last=(0,20) if split=='development' else (20,120)
    for rid in range(first+shard,last,shards):
        dest=folder/f'route_{rid:03d}.csv'
        if dest.exists():continue
        rows=[];start=time.monotonic()
        # Observation factory maps trial%12 to route; place this route at that slot with its new truth fields.
        slot=rid%12;local={**new};local['paths']=np.repeat(routes[rid:rid+1],12,axis=0)
        for key in ['fpaths','f072paths']:local[key]=np.repeat(a[key][rid:rid+1],12,axis=0)
        for key in ['u_base','lev']:local[key]=np.repeat(a[key][rid:rid+1],max(120,rid+1),axis=0)
        local['turns']=np.zeros((12,2))
        for speed in ([25.] if regional else s.SPEEDS):
            for ci in range(4):
                o=q.observations(local,rid,speed,ci);sch=o['sch'];_,tg,dr,*_=q.common(local,rid,speed,'moving',ci);packed=pack_dr(tg,*dr[1],sch,ci)
                rng=np.random.default_rng([20261128,rid,40]);center=rng.normal(0,.05,2)
                if regional:center=rng.uniform(-8,8,2)
                prior=[o['tx'][0]+center[0],o['ty'][0]+center[1],10. if regional else -.05]
                for scenario in (['independent'] if regional else ['independent','mismatch']):
                    z=o['base'].copy();valid=sch['attempt'].copy()
                    if scenario=='mismatch':z+=2*o['u072']-o['up']+o['out']+o['nobase']+20*o['rotunit']+o['rotgeom'];valid &=o['drop']>=.3
                    N=65536 if regional else 4096
                    f=run_filter(d,sch,*packed,z,valid,ci,prior,N,130000+rid*100+int(speed))
                    meta=dict(trial=rid,route=rid,case=q.CASES[ci][0],speed=speed,particles=N,scenario=scenario,mode='regional' if regional else 'tracking',split=split)
                    f=score(f,o['xa'],o['ya'],packed[0][2],packed[1][2],prior,[o['tx'][0],o['ty'][0]],meta)
                    # Retain dense diagnostics separately for first preselected evaluation route only.
                    if rid==20:f.to_csv(R/'results'/f'example_{meta["mode"]}_{ci}_{int(speed)}_{scenario}.csv',index=False)
                    checks=np.unique(np.r_[np.searchsorted(f.distance_km.to_numpy(),s.CHECKS),len(f)-1]);checks=np.minimum(checks,len(f)-1)
                    ff=f.iloc[checks].copy();ff['max_error_m']=f.error_m.max();ff['ever_wrong_fix']=f.wrong_fix.any();ff['first_fix_time_s']=f.loc[f.declared,'time_s'].min();ff['valid_readings']=int(valid.sum());ff['valid_fraction']=valid.sum()/max(1,sch['attempt'].sum());rows.append(ff)
        pd.concat(rows,ignore_index=True).to_csv(dest.with_suffix('.partial'),index=False);dest.with_suffix('.partial').replace(dest);print(dest.name,f'{time.monotonic()-start:.1f}s',flush=True)

if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('stage',choices=['paired','prepare','track','regional']);p.add_argument('--split',default='evaluation',choices=['evaluation','development']);p.add_argument('--shard',type=int,default=0);p.add_argument('--shards',type=int,default=1);args=p.parse_args();(R/f'worker_{args.stage}_{args.shard}.pid').write_text(str(os.getpid()));d=q.load_data()
    if args.stage=='paired':paired(d)
    elif args.stage=='prepare':prepare(d)
    else:heldout(d,args.split,args.stage=='regional',args.shard,args.shards)
