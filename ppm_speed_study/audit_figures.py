"""Map overlays, posterior evolution, endpoint distributions and replay animation."""
from pathlib import Path
import json,io,warnings
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.colors import Normalize
from matplotlib.patches import Circle
from PIL import Image
import visual_audit as v
import stress as q
from analyze import COL,LABEL,BUFFER

ROOT=v.ROOT
CHECKS=['0.5km','1km','2km','3km','5km','7.5km','mission_end'];XD=[.5,1,2,3,5,7.5,10]
TRUE='#172b3a';DR='#df8c2c';SENSOR={'Lite buffer':'#168a57','Toroid 1 Hz buffer':'#8055b5'}

def read_all(folder):return pd.concat([pd.read_csv(p) for p in sorted((q.ROOT/folder).glob('trial_*.csv'))],ignore_index=True)

def trajectory_maps(d):
    p=pd.read_csv(ROOT/'results/trajectory_replays.csv');fig,axes=plt.subplots(3,4,figsize=(15,11),layout='constrained')
    for rid,ax in enumerate(axes.ravel()):
        cx,cy=v.map_panel(ax,d,rid);ss,x,y=d['paths'][rid]
        for case,color in SENSOR.items():
            r=p[(p.trial==rid)&(p.case==case)&(p.scenario=='set2_drop30')]
            ax.plot(r.estimate_easting_m/1000-v.OX-cx,r.estimate_northing_m/1000-v.OY-cy,color=color,lw=1.2,label='Lite magnetic' if case=='Lite buffer' else '1 Hz toroid magnetic',zorder=8)
            if case=='Lite buffer':
                ax.plot(r.dr_easting_m/1000-v.OX-cx,r.dr_northing_m/1000-v.OY-cy,color=DR,lw=1.2,ls='--',label='Dead reckoning',zorder=6)
                good=r[r.attempted&r.valid];ax.scatter(good.true_easting_m/1000-v.OX-cx,good.true_northing_m/1000-v.OY-cy,s=7,c=SENSOR[case],zorder=9,label='Accepted Lite reading')
                missed=r[r.attempted&~r.valid];ax.scatter(missed.true_easting_m/1000-v.OX-cx,missed.true_northing_m/1000-v.OY-cy,marker='x',s=12,c='#b12d46',lw=.7,zorder=9,label='Missing Lite reading')
        ax.set_title(f'Route {rid+1:02d} | trial {rid}',fontsize=10)
    axes[0,0].legend(fontsize=6,loc='best');fig.suptitle('SIMULATION | True path, dead reckoning, magnetic tracking and missing readings',fontsize=14)
    v.save(fig,'04_tracking_over_map','60 m/s; sensor-set-2 aiding + 30% missing. First trial per route, fixed by ID. White/black path: truth. All map pixels are the native GSI grid.')
    # One common diagnostic scale contains every displayed endpoint, without hiding DR tails.
    end=p[(p.scenario=='set2_drop30')].groupby(['trial','case']).tail(1)
    largest=max(abs((end.estimate_easting_m-end.true_easting_m)/1000).max(),abs((end.estimate_northing_m-end.true_northing_m)/1000).max(),
        abs((end.dr_easting_m-end.true_easting_m)/1000).max(),abs((end.dr_northing_m-end.true_northing_m)/1000).max())
    lim=max(.4,np.ceil(largest*1.15*10)/10)
    fig,axes=plt.subplots(3,4,figsize=(14,10.5),layout='constrained')
    for rid,ax in enumerate(axes.ravel()):
        tx=d['paths'][rid,1,-1];ty=d['paths'][rid,2,-1]
        i0=max(0,int((ty-lim)/.0375));i1=min(d['z'].shape[0],int((ty+lim)/.0375)+2);j0=max(0,int((tx-lim)/.0375));j1=min(d['z'].shape[1],int((tx+lim)/.0375)+2)
        ax.imshow(d['z'][i0:i1,j0:j1],origin='lower',extent=[j0*.0375-.01875-tx,(j1-.5)*.0375-tx,i0*.0375-.01875-ty,(i1-.5)*.0375-ty],cmap='RdBu_r',norm=v.map_norm(d),aspect='equal')
        ax.scatter(0,0,c=TRUE,marker='*',s=75,zorder=10,label='Truth')
        for case,color in SENSOR.items():
            r=end[(end.trial==rid)&(end.case==case)].iloc[0];ex=r.estimate_easting_m/1000-v.OX-tx;ey=r.estimate_northing_m/1000-v.OY-ty
            ax.scatter(ex,ey,c=color,s=27,zorder=12,label='Lite' if case=='Lite buffer' else '1 Hz toroid')
            ax.add_patch(Circle((ex,ey),r.r95_m/1000,fill=False,color=color,lw=1.1,zorder=11))
            if case=='Lite buffer':ax.scatter(r.dr_easting_m/1000-v.OX-tx,r.dr_northing_m/1000-v.OY-ty,c=DR,marker='x',s=35,zorder=11,label='DR')
        ax.set_xlim(-lim,lim);ax.set_ylim(-lim,lim);ax.set_title(f'Route {rid+1:02d}',fontsize=10);ax.set_xlabel('East error (km)',fontsize=8);ax.set_ylabel('North error (km)',fontsize=8);ax.tick_params(labelsize=8)
    axes[0,0].legend(fontsize=6);fig.suptitle('SIMULATION | Endpoint estimates and reported 95% radii on the native map',fontsize=14)
    v.save(fig,'05_endpoint_maps','Same fixed 12 trials. Every panel has the same scale, large enough for all DR endpoints. Truth-centered view is evaluation only, not estimator information.')
    fig,axes=plt.subplots(2,2,figsize=(12,9),layout='constrained');observations=[]
    c0=np.random.default_rng([7700,0,0]).normal(0,100.)
    for col,ci in enumerate([0,2]):
        case=q.CASES[ci];r=p[(p.trial==0)&(p.case==case[0])&(p.scenario=='set2_drop30')];cx,cy=v.map_panel(axes[0,col],d,0)
        good=r[r.attempted&r.valid];bad=r[r.attempted&~r.valid]
        axes[0,col].scatter(good.true_easting_m/1000-v.OX-cx,good.true_northing_m/1000-v.OY-cy,c=SENSOR[case[0]],s=16,zorder=9,label='Used reading')
        axes[0,col].scatter(bad.true_easting_m/1000-v.OX-cx,bad.true_northing_m/1000-v.OY-cy,c='#b12d46',marker='x',s=24,zorder=10,label='Missing reading')
        axes[0,col].set_title(f'{LABEL[case[0]]}\n{len(good)} used / {int(r.attempted.sum())} attempted',fontsize=10);axes[0,col].legend(fontsize=8)
        ss,x,y=d['paths'][0];ref=q.s.lookup(d['z'],x,y)+c0
        axes[1,col].plot(ss,ref,color='#7b858d',lw=1,label='Map + known simulation offset')
        axes[1,col].scatter(good.distance_km,good.observed_nT,c=SENSOR[case[0]],s=13,label='Actual simulated observations used')
        axes[1,col].plot(bad.distance_km,np.full(len(bad),ref.min()-15),'|',color='#b12d46',ms=7,label='Missing-reading positions')
        axes[1,col].set_xlabel('Distance along path (km)');axes[1,col].set_ylabel('Magnetic reading (nT)');axes[1,col].grid(alpha=.18);axes[1,col].legend(fontsize=7)
        observations.append(r)
    fig.suptitle('SIMULATION | The individual measurement positions and magnetic sequences',fontsize=14)
    v.save(fig,'11_measurement_points','Fixed trial 0 at 60 m/s, stronger aiding + 30% missing. Reference trace uses the known simulated constant only for this diagnostic; the estimator treats it as unknown.')
    pd.concat(observations).to_csv(ROOT/'results/example_measurements.csv',index=False)

def evolution_and_distributions():
    a=read_all('acquisition');t=pd.concat([read_all('tracking'),read_all('tracking_set2_dropout')],ignore_index=True);end=t[t.score=='mission_end']
    end.to_csv(ROOT/'results/all_endpoint_errors.csv',index=False)
    fig,axes=plt.subplots(3,2,figsize=(12,11),layout='constrained');out=[]
    for col,case in enumerate(['Lite buffer','Toroid 1 Hz buffer']):
        for grade,color,ls in [('nominal','#5367ba','-'),('set2','#cf812c','--')]:
            r=a[(a.case==case)&(a.aiding==grade)&(a.prior=='inside')&a.score.isin(CHECKS)]
            g=r.groupby('score');area=g.area95_km2.median().reindex(CHECKS);mass=g.mass200.mean().reindex(CHECKS)
            accuracy=g.error_m.apply(lambda s:np.mean(s<=200)).reindex(CHECKS);counts=g.valid_readings.median().reindex(CHECKS)
            axes[0,col].plot(XD,area,ls,marker='o',ms=3,color=color,label=grade+' aiding')
            axes[1,col].plot(XD,mass,ls,color=color,label=grade+': model mass at best position')
            axes[1,col].plot(XD,accuracy,ls,color=color,marker='x',ms=4,alpha=.75,label=grade+': empirical MAP within 200 m')
            for j,sc in enumerate(CHECKS):out.append(dict(case=case,aiding=grade,score=sc,distance_km=XD[j],readings=counts.iloc[j],median_area95_km2=area.iloc[j],mean_model_best200=mass.iloc[j],empirical_map_within200=accuracy.iloc[j]))
        axes[0,col].set_yscale('log');axes[0,col].set_title(LABEL[case]);axes[0,col].set_ylabel('Median model 95% region area (km²)');axes[0,col].legend(fontsize=8)
        top=axes[0,col].secondary_xaxis('top');top.set_xticks(XD,[str(int(x)) for x in counts]);top.set_xlabel('Readings accumulated at these checkpoints',fontsize=8);top.tick_params(labelsize=8)
        axes[1,col].set_ylim(0,1.03);axes[1,col].set_ylabel('Model probability / empirical fraction');axes[1,col].legend(fontsize=6)
        r=a[(a.case==case)&(a.aiding=='set2')&(a.prior=='inside')&a.score.isin(CHECKS)]
        g=r.groupby('score');correct=g.correct.mean().reindex(CHECKS);wrong=g.wrong.mean().reindex(CHECKS);none=1-correct-wrong
        axes[2,col].stackplot(XD,correct,wrong,none,colors=['#168a57','#b63a56','#cbd0d5'],labels=['Correct accepted fix','Wrong accepted fix','No accepted fix'],alpha=.85)
        axes[2,col].set_ylim(0,1);axes[2,col].set_ylabel('Fraction of 100 trials: stronger aiding');axes[2,col].legend(fontsize=7,loc='upper right')
        for row in range(3):axes[row,col].set_xlabel('Distance travelled (km)');axes[row,col].grid(alpha=.15)
    fig.suptitle('SIMULATION | More readings shrink the posterior, but do not guarantee a correct fix',fontsize=14)
    v.save(fig,'06_probability_evolution','All 100 trials per case, 25 m/s regional acquisition, 20 x 20 km prior, noisy relative path, 50 m cells. Lines interpolate checkpoint statistics only.')
    pd.DataFrame(out).to_csv(ROOT/'results/ensemble_probability_evolution.csv',index=False)
    # Every endpoint error, including failed/extreme runs, is retained in ECDFs.
    fig,axes=plt.subplots(2,2,figsize=(12,8),layout='constrained')
    specs=[('nominal','Nominal aiding / nominal field'),('set2','Stronger aiding / nominal field'),('set2_drop30','Stronger aiding + 30% missing'),('combined','Combined adverse conditions')]
    for ax,(sc,title) in zip(axes.ravel(),specs):
        subset=end[(end.scenario==sc)&(end.speed==60)]
        allvalues=[]
        for case in BUFFER:
            e=np.sort(subset[subset.case==case].error_m.to_numpy());assert len(e)==100
            ax.step(e,np.arange(1,101)/100,where='post',color=COL[case],label=LABEL[case]);allvalues.extend(e)
        dr=np.sort(subset[subset.case==BUFFER[0]].dr_error_m.to_numpy());ax.step(dr,np.arange(1,101)/100,where='post',color='#7d858c',ls='--',label='DR only');allvalues.extend(dr)
        ax.axvline(200,color='#444444',ls=':',lw=.8);ax.axhline(.95,color='#777777',ls=':',lw=.8)
        ax.set_xscale('log');ax.set_xlim(max(.01,min(allvalues)/1.2),max(allvalues)*1.1);ax.set_ylim(0,1.01)
        ax.set_title(title);ax.set_xlabel('Endpoint error at common 10 km deadline (m)');ax.set_ylabel('Fraction of all 100 errors at or below x');ax.grid(alpha=.18)
    axes[0,0].legend(fontsize=7);fig.suptitle('SIMULATION | Complete error distributions, not only medians',fontsize=14)
    v.save(fig,'09_error_ecdfs','60 m/s, known-start tracking with 50 m per-axis prior. No endpoint is omitted. Combined-case tails are particle-count-sensitive.')
    fig,axes=plt.subplots(1,2,figsize=(13,5.2),layout='constrained');rng=np.random.default_rng(0)
    for ax,sc in zip(axes,['set2_drop30','combined']):
        for offset,case in [(-.16,'Lite buffer'),(.16,'Toroid 1 Hz buffer')]:
            vals=[]
            for rid in range(12):
                e=end[(end.scenario==sc)&(end.speed==60)&(end.case==case)&(end.route==rid)].error_m.to_numpy();vals.append(e)
                ax.scatter(rid+1+offset+rng.uniform(-.06,.06,len(e)),e,c=SENSOR[case],s=15,alpha=.65,label=LABEL[case] if rid==0 else None)
            bp=ax.boxplot(vals,positions=np.arange(1,13)+offset,widths=.22,whis=(0,100),showfliers=False,patch_artist=True,manage_ticks=False)
            for box in bp['boxes']:box.set(facecolor='none',edgecolor=SENSOR[case],linewidth=.8)
            for med in bp['medians']:med.set(color=SENSOR[case],linewidth=1.3)
        ax.set_yscale('log');ax.set_xticks(range(1,13));ax.set_xlabel('Route ID (same as map panels)');ax.set_ylabel('Endpoint error (m), all points shown');ax.set_title('Stronger aiding + 30% loss' if sc=='set2_drop30' else 'Combined adverse case');ax.legend(fontsize=8);ax.grid(alpha=.18)
    fig.suptitle('SIMULATION AUDIT | Does the comparison change with route location?',fontsize=14)
    v.save(fig,'10_error_by_route','8-9 realizations per route; 100 total per device. Boxes show median/IQR and full min-max whiskers. Display jitter is fixed and does not alter results.')

def current_state(d,a,ci,grade,clock):
    sch,tg,dr,*_=q.common(d,0,25.,'moving',ci);dx,dy=dr[grade]
    px=d['paths'][0,1,0]+np.interp(clock,tg,dx);py=d['paths'][0,2,0]+np.interp(clock,tg,dy)
    ds=clock*.025;tx=np.interp(ds,d['paths'][0,0],d['paths'][0,1]);ty=np.interp(ds,d['paths'][0,0],d['paths'][0,2])
    return px,py,tx,ty

def posterior_image(ax,d,a,w,px,py,tx,ty,lim=None,zoom=False,prior=False):
    ox=a['ox'];oy=a['oy'];xorigin=d['paths'][0,1,0];yorigin=d['paths'][0,2,0]
    best=int(w.argmax());bx=px+ox[best];by=py+oy[best]
    if lim is None:
        xmin=ox.min()+min(a['px'].min(),xorigin)-1;xmax=ox.max()+max(a['px'].max(),d['paths'][0,1].max())+1
        ymin=oy.min()+min(a['py'].min(),yorigin)-1;ymax=oy.max()+max(a['py'].max(),d['paths'][0,2].max())+1
        lim=(xmin,xmax,ymin,ymax)
    if zoom:
        cx=px+a['center'][0] if prior else bx;cy=py+a['center'][1] if prior else by;lim=(cx-.8,cx+.8,cy-.8,cy+.8)
    xmin,xmax,ymin,ymax=lim
    i0=max(0,int(ymin/.0375));i1=min(d['z'].shape[0],int(ymax/.0375)+2);j0=max(0,int(xmin/.0375));j1=min(d['z'].shape[1],int(xmax/.0375)+2)
    ax.imshow(d['z'][i0:i1,j0:j1],origin='lower',extent=[j0*.0375-.01875-xorigin,(j1-.5)*.0375-xorigin,i0*.0375-.01875-yorigin,(i1-.5)*.0375-yorigin],cmap='Greys',norm=v.map_norm(d),alpha=.65,aspect='equal',interpolation='nearest')
    ratio=w.reshape(401,401)*len(w);log=np.log10(np.maximum(ratio,1e-20));alpha=np.clip((log+2)/4,0,.9)
    cmap=plt.get_cmap('magma');rgba=cmap(np.clip((log+2)/(np.log10(len(w))+2),0,1));rgba[:,:,3]=alpha
    ax.imshow(rgba,origin='lower',extent=[px+ox.min()-.025-xorigin,px+ox.max()+.025-xorigin,py+oy.min()-.025-yorigin,py+oy.max()+.025-yorigin],interpolation='nearest',aspect='equal')
    ax.scatter(tx-xorigin,ty-yorigin,marker='+',c='#00a67d',s=65,linewidth=1.8,zorder=10,label='Truth')
    if not prior:
        ax.scatter(bx-xorigin,by-yorigin,marker='D',c='#208bd0',edgecolors='white',lw=.5,s=27,zorder=10,label='MAP estimate')
        ax.add_patch(Circle((bx-xorigin,by-yorigin),.2,fill=False,color='#208bd0',lw=1.,zorder=9))
    if not zoom:
        ss,x,y=d['paths'][0];traveled=int(np.argmin((x-tx)**2+(y-ty)**2))+1
        ax.plot(x[:traveled]-xorigin,y[:traveled]-yorigin,color='#006c5a',lw=.7,alpha=.6,zorder=7)
    elif not (xmin<=tx<=xmax and ymin<=ty<=ymax):ax.text(.03,.04,'Truth outside zoom',transform=ax.transAxes,fontsize=8,color='#b63a56',bbox=dict(fc='white',ec='none',alpha=.8))
    ax.set_xlim(xmin-xorigin,xmax-xorigin);ax.set_ylim(ymin-yorigin,ymax-yorigin)
    ax.set_xlabel('East from simulation origin (km)',fontsize=8);ax.set_ylabel('North from simulation origin (km)',fontsize=8);ax.tick_params(labelsize=8)
    truthmass=w[(px+ox-tx)**2+(py+oy-ty)**2<=.2**2].sum();bestmass=w[(ox-ox[best])**2+(oy-oy[best])**2<=.2**2].sum()
    return float(bestmass),float(truthmass),float(np.hypot(bx-tx,by-ty)*1000)

def posterior_snapshots_and_animation(d):
    data={ci:np.load(ROOT/'replays'/f't000_c{ci}_g1.npz') for ci in [0,2]}
    (ROOT/'frames').mkdir(exist_ok=True)
    # Exact equal-clock snapshots use only readings that have become available.
    distances=[0,1,2,3,5,10];fig,axes=plt.subplots(2,6,figsize=(18,7.5),layout='constrained')
    for row,ci in enumerate([0,2]):
        a=data[ci]
        for col,km in enumerate(distances):
            clock=km/.025;k=int(np.searchsorted(a['availability'],clock,side='right')-1);k=min(k,len(a['t'])-1)
            w=a['weights'][np.where(a['snapshot_idx']==k)[0][0]].astype(float);w/=w.sum();px,py,tx,ty=current_state(d,a,ci,1,clock)
            pbest,ptruth,err=posterior_image(axes[row,col],d,a,w,px,py,tx,ty,prior=k==0)
            n=int(a['valid'][:k+1].sum());axes[row,col].set_title(f'{"Lite" if ci==0 else "Toroid 1 Hz"} | {km:g} km | {n} readings\nP(truth ±200 m)={ptruth:.1%}',fontsize=8)
    fig.suptitle('SIMULATION | Actual current-position posteriors as readings accumulate',fontsize=14)
    v.save(fig,'07_posterior_snapshots','Fixed trial 0, stronger aiding, 25 m/s. Purple-to-yellow: model posterior relative to uniform prior; grayscale: actual GSI map. Truth is evaluation only.')
    fig,axes=plt.subplots(3,4,figsize=(15,11),layout='constrained')
    # All first-route examples: local offset posterior, not outcome-selected illustrations.
    for trial,ax in enumerate(axes.ravel()):
        a=np.load(ROOT/'replays'/f't{trial:03d}_c0_g1.npz');k=len(a['t'])-1;w=a['weights'][np.where(a['snapshot_idx']==k)[0][0]].astype(float);w/=w.sum()
        ox=a['ox'];oy=a['oy'];centerx=a['px'][k];centery=a['py'][k];tx=a['tx'][k];ty=a['ty'][k]
        ratio=np.log10(np.maximum(w.reshape(401,401)*len(w),1e-20));ax.imshow(ratio,origin='lower',extent=[ox.min(),ox.max(),oy.min(),oy.max()],cmap='magma',vmin=-2,vmax=np.log10(len(w)),aspect='equal')
        ax.scatter(tx-centerx,ty-centery,marker='+',c='#00c89b',s=45,lw=1.3)
        best=w.argmax();err=np.hypot(centerx+ox[best]-tx,centery+oy[best]-ty)*1000
        ax.set_title(f'Route {trial+1:02d} | MAP error {err:.0f} m',fontsize=9);ax.set_xlabel('East translation (km)',fontsize=8);ax.set_ylabel('North translation (km)',fontsize=8);ax.tick_params(labelsize=8)
    fig.suptitle('SIMULATION AUDIT | Endpoint posteriors for all 12 preselected route examples',fontsize=14)
    v.save(fig,'08_all_example_posteriors','Lite, stronger aiding, regional acquisition at 25 m/s. Same log probability ratio scale in all panels (-2 to log10 160801). Green cross: truth offset.')
    frames=[];records=[]
    # Native current-position grids are advected with measured displacement; weights are never interpolated.
    for fi,clock in enumerate(np.linspace(0,400,41)):
        fig,axes=plt.subplots(2,2,figsize=(12,9));fig.subplots_adjust(left=.07,right=.88,bottom=.17,top=.88,wspace=.28,hspace=.48)
        for col,ci in enumerate([0,2]):
            a=data[ci];k=int(np.searchsorted(a['availability'],clock,side='right')-1);k=min(k,len(a['t'])-1)
            w=a['weights'][np.where(a['snapshot_idx']==k)[0][0]].astype(float);w/=w.sum();px,py,tx,ty=current_state(d,a,ci,1,clock)
            best,truth,err=posterior_image(axes[0,col],d,a,w,px,py,tx,ty,prior=k==0)
            posterior_image(axes[1,col],d,a,w,px,py,tx,ty,zoom=True,prior=k==0)
            n=int(a['valid'][:k+1].sum());axes[0,col].set_title(f'{"PPM-Lite" if ci==0 else "Toroid 1 Hz"} | {n} available readings',fontsize=11)
            axes[1,col].set_title('MAP-centered zoom (1.6 km wide)' if k else 'Prior-center zoom (no unique MAP)',fontsize=9)
            fig.text(.08+col*.49,.04,f'Model P(best ±200 m): {best:.1%} | P(truth ±200 m): {truth:.1%}\nMAP error: {err:.0f} m' if k else 'Uniform prior: no readings and no unique MAP',fontsize=9)
            last=np.flatnonzero(a['valid'][:k+1]);last=int(last[-1]) if len(last) else None
            records.append(dict(frame=fi,time_s=clock,distance_km=clock*.025,case=q.CASES[ci][0],available_readings=n,p_best200=best,p_truth200=truth,error_m=err,posterior_epoch_index=k,
                latest_measurement_time=float(a['t'][last]) if last is not None else np.nan,latest_availability=float(a['availability'][last]) if last is not None else np.nan))
        fig.suptitle(f'SIMULATION REPLAY | {clock:.0f} s | {clock*.025:.2f} km | fixed trial 0',fontsize=13)
        fig.text(.07,.925,'Green +: truth | blue diamond/circle: MAP and 200 m | grayscale: actual GSI map',fontsize=8)
        cbax=fig.add_axes([.915,.21,.014,.62]);cb=fig.colorbar(plt.cm.ScalarMappable(norm=Normalize(-2,np.log10(160801)),cmap='magma'),cax=cbax)
        cb.set_label('Posterior / uniform prior (log10)',fontsize=8);cb.ax.tick_params(labelsize=8)
        buf=io.BytesIO();fig.savefig(buf,format='png',dpi=110,facecolor='white');plt.close(fig);buf.seek(0);im=Image.open(buf).convert('RGB');frames.append(im.copy())
        im.save(ROOT/'frames'/f'frame_{fi:02d}.png')
        if fi in [0,4,12,40]:im.save(ROOT/'figures'/f'animation_frame_{fi:02d}.png')
    duration=[300]*len(frames);duration[0]=1200;duration[-1]=1800
    frames[0].save(ROOT/'posterior_replay.gif',save_all=True,append_images=frames[1:],duration=duration,loop=0,optimize=True)
    pd.DataFrame(records).to_csv(ROOT/'results/animation_frames.csv',index=False)
    print('Posterior snapshots and animation saved',flush=True)

if __name__=='__main__':
    d=q.load_data();trajectory_maps(d);evolution_and_distributions();posterior_snapshots_and_animation(d)
