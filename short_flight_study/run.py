"""Generate hidden truth, expose only noisy inputs, run the frozen experiment, score afterwards."""
from pathlib import Path
import argparse,json,time
import numpy as np
import pandas as pd
from scipy.ndimage import gaussian_filter, map_coordinates, minimum_filter
from engine import Filter,sample,selfcheck
from prepare import path

ROOT=Path(__file__).resolve().parent
CONFIG=json.loads((ROOT/'PROTOCOL.json').read_text())
NOISE=json.loads((ROOT/'data/noise_model.json').read_text())
MAP=np.load(ROOT/'data/map.npz')
Z=MAP['z'];X=MAP['x'];Y=MAP['y'];DX=100.
VALID=minimum_filter(np.isfinite(Z).astype(np.uint8),size=3)>0
IJ=np.argwhere(VALID)
STARTS=np.c_[X[IJ[:,1]],Y[IJ[:,0]]]
DRNG=np.random.default_rng(2026120102)
SPATIAL=gaussian_filter(DRNG.normal(size=Z.shape),300/(np.sqrt(2)*DX))
SPATIAL=(SPATIAL-SPATIAL[VALID].mean())/SPATIAL[VALID].std()
DZ=MAP['dz']

def scenario(name):
    fast,slow=NOISE['flight37']['ou_sigma_nt']
    out=dict(name=name,fast=fast,slow=slow,map_sigma=100.,height_delta=0.,imu_scale=1.,dt=5)
    if name=='ideal_map':out['map_sigma']=0.
    elif name=='quiet_target':out.update(fast=25.,slow=50.)
    elif name=='flight39_stress':out.update(fast=NOISE['flight39']['ou_sigma_nt'][0],slow=NOISE['flight39']['ou_sigma_nt'][1])
    elif name=='height_minus60m':out['height_delta']=-60.
    elif name=='imu_half':out['imu_scale']=.5
    elif name=='imu_double':out['imu_scale']=2.
    elif name=='packet_1s':out['dt']=1
    elif name=='packet_2s':out['dt']=2
    return out

def at(z,pts):
    return map_coordinates(z,[(pts[:,1]-Y[0])/DX,(pts[:,0]-X[0])/DX],order=1,mode='constant',cval=np.nan)

def select_site():
    dest=ROOT/'selected_sites.csv'
    if dest.exists():return pd.read_csv(dest)
    from scipy.ndimage import distance_transform_edt
    safe=distance_transform_edt(np.isfinite(Z))>65
    pool=np.argwhere(safe);rng=np.random.default_rng(2026120103)
    zy,zx=np.gradient(np.where(np.isfinite(Z),Z,0).astype(float),DX)
    rows=[]
    for ident in range(1000):
        i,j=pool[rng.integers(len(pool))];theta=rng.uniform(0,2*np.pi)
        _,rel=path(1250.,theta,0.,.6,step=25.)
        p=rel+np.array([X[j],Y[i]])
        g=np.c_[at(zx,p),at(zy,p)];g-=g.mean(axis=0)
        eig=np.linalg.eigvalsh(g.T@g/len(g))
        rows.append(dict(candidate=ident,x0_m=X[j],y0_m=Y[i],heading_rad=theta,phase=0.,bend_rad=.6,
                         weak_axis_information=eig[0],strong_axis_information=eig[1],regime='map_selected'))
    rows=sorted(rows,key=lambda r:r['weak_axis_information'],reverse=True)
    chosen=[]
    for r in rows:
        if all(np.hypot(r['x0_m']-q['x0_m'],r['y0_m']-q['y0_m'])>10000 for q in chosen):chosen.append(r)
        if len(chosen)==5:break
    for rank,r in enumerate(chosen,1):r['rank']=rank
    pd.DataFrame(chosen).to_csv(dest,index=False)
    # Freeze fresh held-out starts/headings before running any navigation.
    rng=np.random.default_rng(2026120104);r=chosen[0];tests=[]
    for length in [500,1000,1250]:
        for rep in range(10):
            tests.append(dict(route=1000+len(tests),length_m=length,regime='map_selected',rep=rep,
                              x0_m=r['x0_m']+rng.normal()*100,y0_m=r['y0_m']+rng.normal()*100,
                              heading_rad=r['heading_rad']+rng.normal()*np.radians(10),phase=0.,bend_rad=.6,
                              gradient_nt_per_km=np.nan,nominal_seconds=length/5+10))
    pd.DataFrame(tests).to_csv(ROOT/'site_validation_routes.csv',index=False)
    return pd.DataFrame(chosen)

class World:
    def __init__(self,row,sc,seed):
        self.rng=np.random.default_rng(seed);self.sc=sc
        self.p=np.array([row.x0_m,row.y0_m],float);self.v=np.zeros(2)
        self.t=0.;self.scale=sc['imu_scale'];self.bacc=self.rng.normal(size=2)*.02*self.scale
        self.leak=self.rng.normal(size=2)*.02*self.scale
        self.yawerr=self.rng.normal()*np.radians(3.)
        self.bg=self.rng.normal()*np.radians(.01)*self.scale
        self.bias=self.rng.normal()*500.
        self.colour=self.rng.normal(size=2)*np.array([sc['fast'],sc['slow']])
        # Launch coordinate is a noisy observation, not the hidden true start.
        self.launch=self.p+self.rng.normal(size=2)*5.
        self.dr=self.launch.copy();self.drv=np.zeros(2)
    def step(self,acc,yaw):
        dt=self.sc['dt'];rng=self.rng
        ts=np.arange(1,dt+1,dtype=float)
        pts=self.p+ts[:,None]*self.v+.5*ts[:,None]**2*acc
        exact=at(Z,pts)
        mismatch=self.sc['map_sigma']*at(SPATIAL,pts)
        if self.sc['height_delta']:
            mismatch+=self.sc['height_delta']/1000*at(DZ,pts)
        vals=[]
        rho=np.exp(-1/np.array([5.,60.]));sigma=np.array([self.sc['fast'],self.sc['slow']])
        for _ in ts:
            self.colour=self.colour*rho+rng.normal(size=2)*sigma*np.sqrt(1-rho*rho)
            vals.append(self.colour.sum())
        obs=float(np.mean(exact+mismatch+vals)+self.bias+rng.normal()*NOISE['quiet_first_difference_sigma_nt']/np.sqrt(42*dt))
        c=np.cos(yaw);s=np.sin(yaw);rot=np.array([[c,-s],[s,c]])
        measured=rot.T@(acc+self.leak)+self.bacc+rng.normal(size=2)*(.0004*9.80665/np.sqrt(2*dt))
        ym=yaw+self.yawerr+.5*dt*self.bg
        self.yawerr+=self.bg*dt+rng.normal()*np.radians(.005)*np.sqrt(dt/2)
        ag=np.exp(-dt/60)
        self.leak=ag*self.leak+rng.normal(size=2)*.02*self.scale*np.sqrt(1-ag*ag)
        self.p=pts[-1];self.v=self.v+acc*dt;self.t+=dt
        c=np.cos(ym);s=np.sin(ym);ad=np.array([[c,-s],[s,c]])@measured
        self.dr+=self.drv*dt+.5*ad*dt*dt;self.drv+=ad*dt
        return measured,ym,obs

def starts_for(prior,world):
    if prior=='known_start':return np.empty((0,2))
    if prior=='full_survey':return STARTS
    width=10000. if prior=='10km_tile' else 50000.
    origin=np.floor((world.p-np.array([X[0],Y[0]]))/width)*width+np.array([X[0],Y[0]])
    return STARTS[np.all((STARTS>=origin)&(STARTS<origin+width),axis=1)]

def make_filter(prior,world,sc,seed,multiplier=1.):
    sigmas=[500.,sc['fast'],sc['slow'],sc['map_sigma']]
    # The filter is given no spatial mismatch grid, derivative grid, true bias, true yaw, or true motion.
    launch_prior=world.launch if prior=='known_start' else np.zeros(2)
    return Filter(Z,X[0],Y[0],starts_for(prior,world),prior=='known_start',launch_prior,seed,
                  int(CONFIG['particles'][prior]*multiplier),sigmas,NOISE['quiet_first_difference_sigma_nt'],sc['imu_scale'],sc['dt'])

def score(trace,row,prior,sc,seed,audit=False):
    d=trace;err=np.hypot(d[:,3]-d[:,1],d[:,4]-d[:,2]);dr=np.hypot(d[:,6]-d[:,1],d[:,7]-d[:,2])
    confident=(d[:,5]<=100)&(d[:,9]>0)
    good=confident&(err<=100);run=0;acquire=np.nan
    for k,value in enumerate(good):
        run=run+sc['dt'] if value else 0
        if run>=20:acquire=d[k,10];break
    return dict(route=int(row.route),regime=row.regime,length_m=int(row.length_m),rep=int(row.rep),prior=prior,
                scenario=sc['name'],seed=seed,audit=audit,seconds=d[-1,0],actual_length_m=d[-1,10],
                endpoint_m=err[-1],rmse_m=np.sqrt(np.mean(err**2)),p95_error_m=np.percentile(err,95),
                dead_reckoning_endpoint_m=dr[-1],dead_reckoning_rmse_m=np.sqrt(np.mean(dr**2)),
                radius95_m=d[-1,5],coverage95=float(np.mean(err<=d[:,5])),
                confident_fraction=float(confident.mean()),false_confident_fraction=float(np.mean(confident&(err>100))),
                any_false_fix=bool(np.any(confident&(err>100))),acquisition_distance_m=acquire,
                fix_at_end=bool(confident[-1]),good_fix_at_end=bool(good[-1]),
                filter_valid=bool(np.all(d[:,9]>0)),normal_one_way_with_reserve=bool(d[-1,0]+60<=600),
                normal_round_trip_with_reserve=bool(2*d[-1,0]+60<=600))

def open_loop(row,prior,sc,multiplier=1.,audit=False):
    seed=2026121000+int(row.route)*100
    world=World(row,dict(sc,dt=1),seed)
    filt=make_filter(prior,world,sc,seed+({'known_start':1,'10km_tile':2,'50km_tile':3,'full_survey':4}[prior])+int(audit)*50,multiplier)
    dt=sc['dt'];duration=int(np.ceil((row.length_m/5+10)/5))*5
    dist=0.;trace=[];aa=[];yy=[];oo=[]
    for t in range(duration):
        tn=t+1;speed=5*min(1.,tn/10.,max(0.,(duration-tn)/10.))
        frac=min(1.,max(0.,(tn-5)*5/row.length_m))
        angle=row.heading_rad+row.bend_rad*np.sin(2*np.pi*frac+row.phase)
        targetv=speed*np.array([np.cos(angle),np.sin(angle)])
        acc=targetv-world.v
        av=.5*(targetv+world.v);yaw=np.arctan2(av[1],av[0]) if np.linalg.norm(av)>1e-6 else angle
        old=world.p.copy();a,y,o=world.step(acc,yaw);dist+=np.linalg.norm(world.p-old)
        aa.append(a);yy.append(y);oo.append(o)
        if tn%dt==0:
            mean,r95,ess,ok=filt.update(aa,yy,float(np.mean(oo)))
            trace.append([world.t,*world.p,*mean[:2],r95,*world.dr,ess,ok,dist,float(np.mean(oo))])
            aa=[];yy=[];oo=[]
    return np.array(trace),score(np.array(trace),row,prior,sc,seed,audit)

def close_loop(row,sc,magnetic=True):
    seed=2026131000+int(row.route)*100
    world=World(row,dict(sc,dt=1),seed);start=world.launch.copy()
    filt=make_filter('known_start',world,sc,seed+30) if magnetic else None
    _,rel=path(row.length_m,row.heading_rad,row.phase,row.bend_rad,step=100.)
    plan=rel+start
    # Estimate-only waypoint controller. True position/velocity are used solely for logging/scoring.
    targets=np.vstack([plan[1:],start]);phase=0;est=start.copy();vel=np.zeros(2)
    outbound_index=len(plan)-2;out_miss=np.nan;return_miss=np.nan;distance=0.;trace=[];r95=5.;completed=False
    for k in range(540//sc['dt']):
        delta=targets[phase]-est;d=np.linalg.norm(delta)
        if d<30 and (phase!=outbound_index and phase!=len(targets)-1 or np.linalg.norm(vel)<1.5):
            if phase==outbound_index:out_miss=float(np.linalg.norm(world.p-(rel[-1]+np.array([row.x0_m,row.y0_m]))))
            if phase==len(targets)-1:
                return_miss=float(np.linalg.norm(world.p-np.array([row.x0_m,row.y0_m])));completed=True;break
            phase+=1;delta=targets[phase]-est;d=np.linalg.norm(delta)
        target_speed=min(5.,d/8) if phase in [outbound_index,len(targets)-1] else 5.
        command=(target_speed*delta/max(d,1)-vel)/5
        command*=min(1.,.8/max(np.linalg.norm(command),1e-9))
        # An attitude-stabilised acceleration plant; no true-velocity feedback in the controller.
        acc=command+world.rng.normal(size=2)*.015
        yaw=float(np.arctan2(delta[1],delta[0]));old=world.p.copy();aa=[];yy=[];oo=[]
        for _ in range(sc['dt']):
            a,y,o=world.step(acc,yaw);aa.append(a);yy.append(y);oo.append(o)
        distance+=np.linalg.norm(world.p-old)
        if magnetic:
            mean,r95,ess,ok=filt.update(aa,yy,float(np.mean(oo)));est=mean[:2];vel=mean[2:4]
        else:est=world.dr.copy();vel=world.drv.copy();ess=0;ok=True
        trace.append([world.t,*world.p,*est,r95,*world.dr,ess,ok,distance,float(np.mean(oo))])
    if not np.isfinite(return_miss):return_miss=float(np.linalg.norm(world.p-np.array([row.x0_m,row.y0_m])))
    err=float(np.linalg.norm(est-world.p))
    metrics=dict(route=int(row.route),regime=row.regime,length_m=int(row.length_m),rep=int(row.rep),scenario=sc['name'],
                 controller='magnetic_INS' if magnetic else 'dead_reckoning',outbound_miss_m=out_miss,return_miss_m=return_miss,
                 endpoint_estimation_error_m=err,completed_estimated_mission=completed,seconds_with_reserve=world.t+60,
                 actual_distance_m=distance,round_trip_success_100m=bool(completed and out_miss<=100 and return_miss<=100 and world.t+60<=600))
    return np.array(trace),metrics

def save_trace(key,trace):
    np.savez_compressed(ROOT/'traces'/f'{key}.npz',trace=trace,
                        columns=np.array(['t','true_x','true_y','est_x','est_y','radius95','dr_x','dr_y','ess','valid','distance','observation_nt']))

def run_table(rows,scenario_names,priors,outfile,multiplier=1.,audit=False):
    dest=ROOT/'results'/outfile
    results=pd.read_csv(dest).to_dict('records') if dest.exists() else []
    done={(int(r['route']),r['scenario'],r['prior']) for r in results}
    start=time.time()
    for row in rows.itertuples():
        for name in scenario_names:
            sc=scenario(name)
            for prior in priors:
                if (int(row.route),name,prior) in done:continue
                trace,metrics=open_loop(row,prior,sc,multiplier,audit)
                results.append(metrics);done.add((int(row.route),name,prior))
                key=f'{"audit_" if audit else ""}{int(row.route)}_{name}_{prior}'
                save_trace(key,trace)
                pd.DataFrame(results).to_csv(dest,index=False)
                if len(results)%8==0:print(outfile,len(results),'last',int(row.route),name,prior,'endpoint',round(metrics['endpoint_m']),'elapsed_s',round(time.time()-start),flush=True)
    return pd.DataFrame(results)

def main():
    ap=argparse.ArgumentParser();ap.add_argument('stage',choices=['check','pilot','main','sensitivity','audit','site','closed_loop','all'])
    ap.add_argument('--length',type=int);ap.add_argument('--regime',choices=['shallow','medium','sharp']);args=ap.parse_args()
    select_site()
    rows=pd.read_csv(ROOT/'routes.csv');pilot=rows[rows.rep==0]
    priors=CONFIG['priors'];stage=args.stage
    if stage=='check':selfcheck();return
    if stage=='pilot':run_table(pilot.head(3),['nominal'],priors,'pilot.csv');return
    if stage in ['main','all']:
        subset=rows
        if args.length:subset=subset[subset.length_m==args.length]
        if args.regime:subset=subset[subset.regime==args.regime]
        outfile=f'main_{args.length}_{args.regime}.csv' if args.length or args.regime else 'main.csv'
        run_table(subset,['nominal'],priors,outfile)
    if stage in ['sensitivity','all']:
        run_table(pilot,['ideal_map','quiet_target','flight39_stress','height_minus60m','imu_half','imu_double','packet_1s','packet_2s'],['known_start','10km_tile'],'sensitivity.csv')
    if stage in ['audit','all']:run_table(pilot,['nominal'],priors,'audit.csv',2.,True)
    if stage in ['site','all']:
        site=pd.read_csv(ROOT/'site_validation_routes.csv')
        run_table(site,['nominal'],priors,'site.csv')
        run_table(site,['quiet_target'],['known_start','10km_tile'],'site_quiet_target.csv')
    if stage in ['closed_loop','all']:
        site=pd.read_csv(ROOT/'site_validation_routes.csv')
        chosen=pd.concat([rows[rows.length_m==1000],site],ignore_index=True)
        dest=ROOT/'results/closed_loop.csv';results=pd.read_csv(dest).to_dict('records') if dest.exists() else []
        done={(int(r['route']),r['scenario'],r['controller']) for r in results}
        for row in chosen.itertuples():
            for name in (['nominal','quiet_target'] if row.regime=='map_selected' else ['nominal']):
                for magnetic in [True,False]:
                    controller='magnetic_INS' if magnetic else 'dead_reckoning'
                    if (int(row.route),name,controller) in done:continue
                    tr,metrics=close_loop(row,scenario(name),magnetic);results.append(metrics)
                    pd.DataFrame(results).to_csv(dest,index=False)
                    save_trace(f'closed_{int(row.route)}_{name}_{controller}',tr)
                if len(results)%10==0:print('closed loop',len(results),flush=True)

if __name__=='__main__':main()
