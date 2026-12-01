"""Generate source-map/path audit, exact posterior replays and full distributions."""
import os
os.environ.setdefault('OPENBLAS_NUM_THREADS','1');os.environ.setdefault('OMP_NUM_THREADS','1')
from pathlib import Path
import argparse,inspect,importlib,sys,json,hashlib,warnings
import numpy as np
import pandas as pd
import rasterio
from rasterio.enums import Resampling
from scipy.ndimage import gaussian_filter,distance_transform_edt
from scipy.stats import chi2
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.colors import TwoSlopeNorm,Normalize
import matplotlib.patheffects as pe
from PIL import Image
import stress as q
import stress_kernel as kernel
from analyze import COL,LABEL,BUFFER

BASE=q.BASE;ROOT=BASE/'visual_audit';OX=607.2;OY=1520.325
for name in ['figures','results','replays','tmp']:(ROOT/name).mkdir(parents=True,exist_ok=True)

def save(fig,name,caption):
    fig.set_layout_engine('constrained',rect=(0,.07,1,.93));fig.text(.045,.014,caption,fontsize=8,color='#52616b')
    for ext in ['png','pdf']:fig.savefig(ROOT/'figures'/f'{name}.{ext}',dpi=170,bbox_inches='tight',facecolor='white')
    plt.close(fig)

def overview_raster():
    with rasterio.open(q.s.SOURCE) as r:
        h=1600;w=round(r.width*h/r.height)
        z=r.read(1,out_shape=(h,w),resampling=Resampling.average,masked=True).filled(np.nan).astype(float)[::-1]
        z[z>1e30]=np.nan
        extent=[r.bounds.left/1000,r.bounds.right/1000,r.bounds.bottom/1000,r.bounds.top/1000]
    return z,extent

def fit_center(path):
    u=np.linspace(-5,5,6001);v=.7*np.sin(2*np.pi*(u+5)/10);arc=np.r_[0,np.cumsum(np.hypot(np.diff(u),np.diff(v)))]
    s,x,y=path;uu=np.interp(s,arc,u);vv=np.interp(s,arc,v)
    X=np.column_stack([np.ones(len(s)),uu,vv]);cx=np.linalg.lstsq(X,x,rcond=None)[0];cy=np.linalg.lstsq(X,y,rcond=None)[0]
    assert max(abs(X@cx-x).max(),abs(X@cy-y).max())<1e-9
    return cx[0],cy[0]

def map_panel(ax,d,rid,pad=.65):
    ss,x,y=d['paths'][rid];cx,cy=fit_center(d['paths'][rid]);x0=x.min()-pad;x1=x.max()+pad;y0=y.min()-pad;y1=y.max()+pad
    i0=max(0,int(y0/.0375));i1=min(d['z'].shape[0],int(y1/.0375)+2);j0=max(0,int(x0/.0375));j1=min(d['z'].shape[1],int(x1/.0375)+2)
    norm=map_norm(d)
    ax.imshow(d['z'][i0:i1,j0:j1],origin='lower',extent=[j0*.0375-.01875-cx,(j1-.5)*.0375-cx,i0*.0375-.01875-cy,(i1-.5)*.0375-cy],cmap='RdBu_r',norm=norm,interpolation='nearest',aspect='equal')
    ax.plot(x-cx,y-cy,color='white',lw=2.6,path_effects=[pe.Stroke(linewidth=3.7,foreground='#172b3a'),pe.Normal()])
    ax.scatter(x[0]-cx,y[0]-cy,s=24,c='#142b3b',marker='o',zorder=7);ax.scatter(x[-1]-cx,y[-1]-cy,s=28,c='#142b3b',marker='s',zorder=7)
    ax.set_xlabel('East from route center (km)',fontsize=8);ax.set_ylabel('North from route center (km)',fontsize=8);ax.tick_params(labelsize=8)
    return cx,cy

_norm=None
def map_norm(d):
    global _norm
    if _norm is None:
        z=d['z'][::4,::4];lo,hi=np.nanpercentile(z,[2,98]);_norm=TwoSlopeNorm(vmin=lo,vcenter=0,vmax=hi) if lo<0<hi else Normalize(lo,hi)
    return _norm

def selection_audit(d):
    z=d['z'].astype(float);mask=np.isfinite(z);gy,gx=np.gradient(np.where(mask,z,0.),.0375);g=gaussian_filter(np.hypot(gx,gy),.5/.0375)
    del gx,gy
    clear=distance_transform_edt(mask)*.0375;allowed=np.argwhere(clear>12);gv=g[allowed[:,0],allowed[:,1]];cuts=np.quantile(gv,[0,1/3,2/3,1]);rng=np.random.default_rng(20261127)
    manifests=[];maxdiff=0.;all_gradient=[];route_table=[]
    for rid in range(12):
        band=rid%3;ix=np.flatnonzero((gv>=cuts[band])&(gv<=cuts[band+1]));i,j=allowed[rng.choice(ix)];angle=rng.uniform(0,2*np.pi)
        u=np.linspace(-5,5,6001);vv=.7*np.sin(2*np.pi*(u+5)/10);x=j*.0375+u*np.cos(angle)-vv*np.sin(angle);y=i*.0375+u*np.sin(angle)+vv*np.cos(angle)
        arc=np.r_[0,np.cumsum(np.hypot(np.diff(x),np.diff(y)))];ss=d['paths'][rid,0];rx=np.interp(ss,arc,x);ry=np.interp(ss,arc,y)
        diff=max(abs(rx-d['paths'][rid,1]).max(),abs(ry-d['paths'][rid,2]).max());maxdiff=max(maxdiff,diff)
        pg=q.s.lookup(g,d['paths'][rid,1],d['paths'][rid,2]);all_gradient.append(pg)
        manifests.append(dict(route=rid+1,band=['lower','middle','upper'][band],center_easting_m=OX*1000+j*37.5,center_northing_m=OY*1000+i*37.5,
            center_gradient_nT_km=g[i,j],center_clearance_km=clear[i,j],rotation_deg=np.degrees(angle),path_gradient_median_nT_km=np.median(pg),path_gradient_p90_nT_km=np.quantile(pg,.9),reconstruction_max_m=diff*1000))
        for k in range(len(ss)):route_table.append(dict(route=rid+1,distance_km=ss[k],easting_m=OX*1000+d['paths'][rid,1,k]*1000,northing_m=OY*1000+d['paths'][rid,2,k]*1000))
    assert maxdiff<1e-8 and all(x['center_clearance_km']>12 for x in manifests)
    table=pd.DataFrame(manifests);table.to_csv(ROOT/'results/selection_manifest.csv',index=False);pd.DataFrame(route_table).to_csv(ROOT/'results/dense_routes.csv',index=False)
    report={'seed':20261127,'source_map':str(q.s.SOURCE),'native_cell_m':37.5,'full_valid_area_km2':float(mask.sum()*.0375**2),
       'eligible_center_area_km2':float(len(allowed)*.0375**2),'eligible_gradient_cuts':cuts.tolist(),'routes_per_band':table.band.value_counts().to_dict(),
       'all_routes_reconstructed_max_m':maxdiff*1000,'same_curve_shape':True,'selection_uses_matching_results':False,
       'unbiased_population_claim':False,'limits':['12 km interior restriction','one rotated curve shape','12 spatial placements','100 fields are not 100 route shapes']}
    (ROOT/'results/selection_checks.json').write_text(json.dumps(report,indent=2))
    zz,ext=overview_raster();fig,axes=plt.subplots(1,2,figsize=(14,8),layout='constrained');norm=map_norm(d)
    im=axes[0].imshow(zz,origin='lower',extent=ext,cmap='RdBu_r',norm=norm,aspect='equal')
    step=12;xx=OX+np.arange(0,z.shape[1],step)*.0375;yy=OY+np.arange(0,z.shape[0],step)*.0375
    axes[0].contour(xx,yy,clear[::step,::step],levels=[12],colors=['#333333'],linewidths=.6,linestyles='--')
    bands=['#168a57','#ce812e','#8055b5']
    for rid,row in enumerate(manifests):
        ss,x,y=d['paths'][rid];axes[0].plot(OX+x,OY+y,color='white',lw=1.4,path_effects=[pe.Stroke(linewidth=2.5,foreground='#172b3a'),pe.Normal()])
        cx=row['center_easting_m']/1000;cy=row['center_northing_m']/1000;axes[0].scatter(cx,cy,c=bands[rid%3],s=20,edgecolors='#172b3a',lw=.5)
        axes[0].annotate(str(rid+1),(cx,cy),xytext=(4,3),textcoords='offset points',fontsize=8,color='#172b3a',bbox=dict(fc='white',ec='none',alpha=.85,pad=.4))
    axes[0].set_title('Actual GSI map and all 12 simulated paths');axes[0].set_xlabel('UTM 43N easting (km)');axes[0].set_ylabel('UTM 43N northing (km)')
    axes[1].imshow(np.where(clear[::step,::step]>12,1,np.nan),origin='lower',extent=ext,cmap='Greys',vmin=0,vmax=2,aspect='equal')
    for band,color in enumerate(bands):
        subset=table.iloc[band::3];axes[1].scatter(subset.center_easting_m/1000,subset.center_northing_m/1000,c=color,s=42,label=['Lower','Middle','Upper'][band]+' gradient third')
    for row in manifests:axes[1].annotate(str(row['route']),(row['center_easting_m']/1000,row['center_northing_m']/1000),xytext=(4,3),textcoords='offset points',fontsize=8)
    axes[1].set_title('Eligible interior centers and fixed-seed selection');axes[1].set_xlabel('UTM 43N easting (km)');axes[1].set_ylabel('UTM 43N northing (km)');axes[1].legend(fontsize=8)
    fig.colorbar(im,ax=axes[0],shrink=.6,label='Reference magnetic anomaly (nT); 2-98% color limits')
    fig.suptitle('SIMULATION AUDIT | The reference map and the paths actually used',fontsize=15)
    save(fig,'01_map_and_selection','Matching: native 37.5 m grid. Overview display: about 140 m averages. Dashed contour: 12 km interior restriction; no political boundaries.')
    fig,axes=plt.subplots(3,4,figsize=(15,11),layout='constrained')
    for rid,ax in enumerate(axes.ravel()):
        map_panel(ax,d,rid);ax.set_title(f'Route {rid+1:02d} | {manifests[rid]["band"]} center-gradient third',fontsize=10)
    fig.suptitle('SIMULATION AUDIT | Every original path, on its local native magnetic map',fontsize=15)
    save(fig,'02_all_routes','Same global magnetic color scale in every panel. Circle: start; square: 10 km endpoint. These are 12 placements of one curved path shape.')
    fig,axes=plt.subplots(1,3,figsize=(14,4.8),layout='constrained')
    vals=[g[mask][::40],gv[::30],np.concatenate(all_gradient)]
    for v,label,color in zip(vals,['All surveyed cells','Eligible interior centers','All sampled route positions'],['#7b858d','#5367ba','#168a57']):
        v=np.sort(v[np.isfinite(v)]);axes[0].plot(v,np.arange(1,len(v)+1)/len(v),label=label,color=color)
    axes[0].set_xscale('log');axes[0].set_xlabel('Smoothed map gradient (nT/km)');axes[0].set_ylabel('Empirical fraction of spatial samples');axes[0].legend(fontsize=7);axes[0].grid(alpha=.18)
    axes[1].bar(['Lower','Middle','Upper'],[4,4,4],color=bands);axes[1].set_ylim(0,5);axes[1].set_ylabel('Selected route centers');axes[1].set_title('Four per eligible-gradient third')
    for band,color in enumerate(bands):
        rid=np.arange(band,12,3);axes[2].scatter(rid+1,table.iloc[rid].center_gradient_nT_km,c=color,marker='o',label='Center' if band==0 else None)
        axes[2].scatter(rid+1,table.iloc[rid].path_gradient_median_nT_km,c=color,marker='x',label='Whole-path median' if band==0 else None)
    axes[2].set_yscale('log');axes[2].set_xlabel('Route ID');axes[2].set_ylabel('Gradient (nT/km)');axes[2].set_xticks(range(1,13));axes[2].legend(fontsize=8);axes[2].grid(alpha=.18)
    fig.suptitle('SIMULATION AUDIT | Reproducible stratification is not proof of population-wide lack of bias',fontsize=14)
    save(fig,'03_selection_bias_audit','Spatial CDFs are descriptive, not independent-sample significance tests. Interior avoidance and the single path shape remain selection limits.')
    print('Route generator reproduced; selection checks and map figures saved',flush=True)

def replay_module():
    src=inspect.getsource(kernel.grid_search.py_func)
    assert src.count('    return out')==1
    src=src.replace('def grid_search(','def grid_replay(').replace('score_idx,cell):','score_idx,cell,snapshot_idx,snapshots):')
    src=src.replace('xmin=ox.min();','jsnap=0; xmin=ox.min();')
    record='''        if jsnap<len(snapshot_idx) and k==snapshot_idx[jsnap]:
            high=np.max(logp)
            if high>-1e90:
                ww=np.exp(logp-high);ww/=ww.sum();snapshots[jsnap,:]=ww
            jsnap+=1
'''
    src=src.replace('    return out',record+'    return out')
    path=ROOT/'grid_replay.py';path.write_text('"""Recording-only copy of stress_kernel.grid_search; verified against saved outputs."""\nimport numpy as np\nfrom numba import njit\nfrom stress_kernel import point,field_step\n\n'+src)
    sys.path.insert(0,str(ROOT));importlib.invalidate_caches();return importlib.import_module('grid_replay').grid_replay

def track_replays(d):
    rows=[];checks=[];speed=60.
    for trial in range(12):
        original=pd.read_csv(q.ROOT/'tracking'/f'trial_{trial:03d}.csv')
        extra=pd.read_csv(q.ROOT/'tracking_set2_dropout'/f'trial_{trial:03d}.csv');original=pd.concat([original,extra])
        for ci in [0,2]:
            case=q.CASES[ci];o=q.observations(d,trial,speed,ci);sch=o['sch']
            for scenario in ['nominal','set2_drop30','combined']:
                z,valid,grade=q.scenario_input(o,scenario);dx,dy,_,_=o['dr'][grade]
                p=np.array([.00632455532,.00316227766,.00632455532,.00316227766,1800.,np.sqrt(.05**2+(speed*np.radians(.2))**2/2)]) if grade==0 else np.array([np.radians(2),np.radians(1),.02,0.,300.,np.sqrt(.3**2+(speed*np.radians(.2))**2/2)])
                seed=8000+100*trial+int(speed);a=kernel.filter_track(d['z'],d['fmap'],z,valid,sch['t'],sch['dist'],o['tx'],o['ty'],dx,dy,sch['Fs'],sch['Qs'],sch['P0'],case[4],p,seed,1536,np.arange(len(sch['t'])))
                orig=original[(original.case==case[0])&(original.speed==speed)&(original.scenario==scenario)].set_index('score')
                for k in sch['ix']:
                    old=orig.loc[sch['labels'][int(k)]];assert np.allclose([a[k,2],a[k,3],a[k,5]],[old.error_m,old.r95_m,old.dr_error_m],rtol=1e-9,atol=1e-6)
                offset=np.random.RandomState(seed).normal(0,.05,2)
                for k in range(len(sch['t'])):
                    rows.append(dict(trial=trial,route=trial+1,case=case[0],scenario=scenario,speed=speed,time_s=sch['t'][k],distance_km=sch['dist'][k],
                        attempted=bool(sch['attempt'][k]),valid=bool(valid[k]),observed_nT=z[k] if sch['attempt'][k] else np.nan,
                        true_easting_m=(OX+o['tx'][k])*1000,true_northing_m=(OY+o['ty'][k])*1000,
                        estimate_easting_m=(OX+a[k,6])*1000,estimate_northing_m=(OY+a[k,7])*1000,
                        dr_easting_m=(OX+o['tx'][0]+offset[0]+dx[k])*1000,dr_northing_m=(OY+o['ty'][0]+offset[1]+dy[k])*1000,
                        error_m=a[k,2],r95_m=a[k,3],valid_so_far=int(a[k,8])))
                checks.append(dict(trial=trial,case=case[0],scenario=scenario,checkpoints_match=True))
        print('Tracking replay route',trial+1,'/12 verified',flush=True)
    pd.DataFrame(rows).to_csv(ROOT/'results/trajectory_replays.csv',index=False);pd.DataFrame(checks).to_csv(ROOT/'results/trajectory_checks.csv',index=False)

def prior_center(trial):
    rng=np.random.default_rng([8100,trial%12,trial//12,2026]);return rng.uniform(-8,8,2)

def probability_replays(d):
    replay=replay_module();metricrows=[];verification=[];speed=25.;cell=.05
    for trial in range(12):
        original=pd.read_csv(q.ROOT/'acquisition'/f'trial_{trial:03d}.csv');center=prior_center(trial)
        xx,yy=np.meshgrid(np.linspace(-10,10,401)+center[0],np.linspace(-10,10,401)+center[1]);ox,oy=xx.ravel(),yy.ravel()
        for ci in [0,2]:
            case=q.CASES[ci];o=q.observations(d,trial,speed,ci);sch=o['sch']
            for grade in ([0,1] if trial==0 else [1]):
                dx,dy,_,_=o['dr'][grade];px=o['tx'][0]+dx;py=o['ty'][0]+dy
                gx,gy=np.meshgrid(np.linspace(px.min()+ox.min(),px.max()+ox.max(),80),np.linspace(py.min()+oy.min(),py.max()+oy.max(),80));fs=q.s.lookup(d['fmap'],gx.ravel(),gy.ravel());cov=q.s.lookup(d['z'],gx.ravel(),gy.ravel());ok=np.isfinite(fs)&np.isfinite(cov);scale=np.sqrt(np.mean(fs[ok]**2)) if ok.any() else 1.
                clock=np.linspace(0,sch['budget'],41)
                frame_idx=np.clip(np.searchsorted(sch['avail'],clock,side='right')-1,0,len(sch['t'])-1).astype(int)
                snap_idx=np.unique(np.r_[sch['ix'],frame_idx if trial==0 else [sch['ix'][-1]]]).astype(np.int64)
                weights=np.zeros((len(snap_idx),len(ox)),np.float32);scores=np.unique(np.r_[sch['ix'],frame_idx if trial==0 else []]).astype(np.int64)
                a=replay(d['z'],o['base'],sch['attempt'],px,py,o['tx'],o['ty'],sch['Fs'],sch['Qs'],sch['P0'],case[4],ox,oy,scale,scores,cell,snap_idx,weights)
                assert np.allclose(weights.sum(axis=1),1,atol=2e-6)
                orig=original[(original.case==case[0])&(original.aiding==('set2' if grade else 'nominal'))&(original.prior=='inside')].set_index('score')
                for k in sch['ix']:
                    row=a[np.where(scores==k)[0][0]];old=orig.loc[sch['labels'][int(k)]]
                    assert np.allclose(row[[0,1,2,4,5,8,9]],[old.error_m,old.area95_km2,old.mass200,old.valid_readings,old.covered,old.boundary_mass,old.valid_prior_area_km2],rtol=1e-8,atol=1e-6)
                    assert np.isclose(chi2.sf(row[3],max(1,row[4]-1)),old.gof_p,atol=1e-8)
                for j,k in enumerate(scores):
                    row=a[j];wi=weights[np.where(snap_idx==k)[0][0]].astype(float);wi/=wi.sum();truth=(ox+px[k]-o['tx'][k])**2+(oy+py[k]-o['ty'][k])**2<=.2**2
                    metricrows.append(dict(trial=trial,route=trial+1,case=case[0],aiding='set2' if grade else 'nominal',epoch=int(k),time_s=sch['t'][k],availability_s=sch['avail'][k],distance_km=sch['dist'][k],
                        valid_readings=int(row[4]),error_m=row[0],area95_km2=row[1],p_best200=row[2],p_truth200=float(wi[truth].sum()),gof_p=float(chi2.sf(row[3],max(1,row[4]-1)))))
                name=f't{trial:03d}_c{ci}_g{grade}.npz'
                np.savez_compressed(ROOT/'replays'/name,weights=weights,snapshot_idx=snap_idx,score_idx=scores,metrics=a,ox=ox,oy=oy,px=px,py=py,t=sch['t'],availability=sch['avail'],distance=sch['dist'],tx=o['tx'],ty=o['ty'],clock=clock,frame_idx=frame_idx,center=center,valid=sch['attempt'])
                verification.append(dict(trial=trial,case=case[0],aiding='set2' if grade else 'nominal',checkpoints_match=True,snapshots=len(snap_idx)))
        print('Probability replay route',trial+1,'/12 verified',flush=True)
    pd.DataFrame(metricrows).to_csv(ROOT/'results/posterior_metrics.csv',index=False);pd.DataFrame(verification).to_csv(ROOT/'results/posterior_checks.csv',index=False)

def main():
    p=argparse.ArgumentParser();p.add_argument('stage',choices=['selection','tracking','probability','all']);args=p.parse_args();d=q.load_data()
    if args.stage in ['selection','all']:selection_audit(d)
    if args.stage in ['tracking','all']:track_replays(d)
    if args.stage in ['probability','all']:probability_replays(d)

if __name__=='__main__':main()
