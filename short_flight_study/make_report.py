"""Publish complete results, including failures, with reproducible figures and audit tables."""
from pathlib import Path
import hashlib,html,json,zipfile
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.colors import TwoSlopeNorm
from pyproj import Transformer
from prepare import path

ROOT=Path(__file__).resolve().parent;PARENT=ROOT.parent
CFG=json.loads((ROOT/'PROTOCOL.json').read_text());N=json.loads((ROOT/'data/noise_model.json').read_text())
M=np.load(ROOT/'data/map.npz');X=M['x'];Y=M['y'];Z=M['z']
COL=dict(shallow='#d19b28',medium='#3d8f96',sharp='#7558a4',mag='#167f83',dr='#c26d32',quiet='#5570b6',ink='#24344a')
REG=['shallow','medium','sharp'];PRIORS=CFG['priors'];LEN=CFG['lengths_m']
PLABEL={'known_start':'Known launch','10km_tile':'10 × 10 km tile','50km_tile':'50 × 50 km tile','full_survey':'Full supplied GSI survey'}
plt.rcParams.update({'font.family':'DejaVu Sans','font.size':10,'axes.titlesize':12,'axes.labelsize':10,
 'figure.facecolor':'#fbfaf7','axes.facecolor':'#fbfaf7','axes.spines.top':False,'axes.spines.right':False,
 'axes.edgecolor':'#bec3c9','text.color':COL['ink'],'axes.labelcolor':COL['ink'],'xtick.color':COL['ink'],
 'ytick.color':COL['ink'],'grid.color':'#d5d8da','grid.alpha':.45,'savefig.facecolor':'#fbfaf7'})

def save(fig,name):
    fig.savefig(ROOT/'figures'/f'{name}.png',dpi=180,bbox_inches='tight')
    fig.savefig(ROOT/'figures'/f'{name}.svg',bbox_inches='tight');plt.close(fig)

def wilson(k,n):
    if n==0:return np.nan,np.nan
    z=1.95996398454;p=k/n;v=1+z*z/n
    c=(p+z*z/(2*n))/v;h=z*np.sqrt(p*(1-p)/n+z*z/(4*n*n))/v
    return max(0,min(p,c-h)),min(1,max(p,c+h))

def aggregate(d):
    rows=[]
    for key,g in d.groupby(['scenario','prior','regime','length_m']):
        r=dict(zip(['scenario','prior','regime','length_m'],key));n=len(g)
        r.update(n=n,endpoint_median_m=g.endpoint_m.median(),endpoint_p90_m=g.endpoint_m.quantile(.9),
                 rmse_median_m=g.rmse_m.median(),dr_endpoint_median_m=g.dead_reckoning_endpoint_m.median(),
                 coverage95_mean=g.coverage95.mean(),any_false_fix_count=int(g.any_false_fix.sum()),
                 acquisition_count=int(g.acquisition_distance_m.notna().sum()) if r['prior']!='known_start' else 0,
                 confident_end_count=int(g.fix_at_end.sum()),good_fix_end_count=int(g.good_fix_at_end.sum()))
        for threshold in [25,50,100,200]:
            k=int((g.endpoint_m<=threshold).sum());lo,hi=wilson(k,n)
            r.update({f'within_{threshold}m_count':k,f'within_{threshold}m_wilson_low':lo,f'within_{threshold}m_wilson_high':hi})
        rows.append(r)
    return pd.DataFrame(rows)

def trace(ident,scenario,prior):
    return np.load(ROOT/'traces'/f'{ident}_{scenario}_{prior}.npz')['trace']

def field_map(ax,extent=None,vlim=800):
    im=ax.imshow(Z,origin='lower',extent=[(X[0]-50)/1000,(X[-1]+50)/1000,(Y[0]-50)/1000,(Y[-1]+50)/1000],
              cmap='RdBu_r',norm=TwoSlopeNorm(vmin=-vlim,vcenter=0,vmax=vlim),interpolation='nearest',rasterized=True)
    if extent:ax.set_xlim(extent[:2]);ax.set_ylim(extent[2:])
    ax.set_xlabel('Local east (km)');ax.set_ylabel('Local north (km)');ax.set_aspect('equal')
    return im

def noise_figure():
    f=pd.read_csv(PARENT/'interference_study/calibration_0038/results/revised_calibration/flight_37_corrected_native.csv')
    f=f[(f.t>=20)&(f.t<330)&(f.ina_a>12)].copy();base=f.corrected_total_nt.mean()
    fig,ax=plt.subplots(2,2,figsize=(12,8.2),layout='constrained')
    ax[0,0].plot(f.t,f.corrected_total_nt-base,color='#aeb5be',lw=.45,label='~42 Hz disjoint pairs')
    one=f.groupby(f.t.astype(int)).agg(t=('t','mean'),b=('corrected_total_nt','mean'))
    five=f.groupby((f.t//5).astype(int)).agg(t=('t','mean'),b=('corrected_total_nt','mean'))
    ax[0,0].plot(one.t,one.b-base,lw=1.1,color=COL['mag'],label='1 s averages')
    ax[0,0].plot(five.t,five.b-base,lw=1.4,color=COL['dr'],label='5 s averages')
    ax[0,0].set(title='Measured Flight 37: slow variation survives averaging',xlabel='Recording time (s)',ylabel='Corrected field − flight mean (nT)')
    ax[0,0].legend(fontsize=8,loc='lower left');ax[0,0].grid()
    l=np.array(N['flight37']['lags_s']);g=np.array(N['flight37']['semivariogram_nt2']);tt=np.linspace(.01,65,400)
    sig=np.array(N['flight37']['ou_sigma_nt']);tau=np.array([5.,60.])
    model=((1-np.exp(-tt[:,None]/tau))*sig**2).sum(axis=1)
    ax[0,1].plot(l,np.sqrt(g),'o',color=COL['ink'],label='Measured √semivariogram')
    ax[0,1].plot(tt,np.sqrt(model),color=COL['mag'],label='Frozen two-timescale fit')
    ax[0,1].set(title='Empirical time correlation, not pure sensor noise',xlabel='Lag (s)',ylabel='√semivariogram (nT)');ax[0,1].legend(fontsize=8);ax[0,1].grid()
    t=np.geomspace(1/42,60,300);white=N['quiet_first_difference_sigma_nt']/np.sqrt(42*t)
    var=np.sum(2*sig[:,None]**2*(tau[:,None]/t)**2*(t/tau[:,None]+np.expm1(-t/tau[:,None])),axis=0)
    ax[1,0].loglog(t,white,color=COL['quiet'],label='Rapid component alone: assumed white')
    ax[1,0].loglog(t,np.sqrt(var+white**2),color=COL['mag'],label='Rapid + fitted slow components')
    ax[1,0].loglog(t,np.sqrt(var+white**2+500**2),'--',color=COL['dr'],label='Also includes assumed 500 nT flight bias')
    ax[1,0].axvline(5,color='#999',lw=.8);ax[1,0].set(title='Averaging has a floor when errors persist',xlabel='Averaging time (s)',ylabel='Scenario standard deviation (nT)');ax[1,0].legend(fontsize=8);ax[1,0].grid(which='both')
    for wave,c in [(300,COL['dr']),(700,COL['mag']),(1000,COL['quiet'])]:
        ax[1,1].plot(t,np.abs(np.sinc(5*t/wave)),color=c,label=f'{wave} m wavelength')
    ax[1,1].set(title='Long averages also smooth real magnetic features',xlabel='Averaging time at 5 m/s (s)',ylabel='Retained amplitude of an illustrative spatial wave',xlim=(0,60),ylim=(0,1.05));ax[1,1].legend(fontsize=8);ax[1,1].grid()
    fig.suptitle('More samples remove rapid jitter; they do not erase drift or calibration uncertainty',fontsize=16)
    save(fig,'01_noise_and_averaging')

def route_figure(routes,sites):
    fig=plt.figure(figsize=(12,7.5),layout='constrained');gs=fig.add_gridspec(1,2,width_ratios=[1.1,1]);ax=fig.add_subplot(gs[0]);right=gs[1].subgridspec(3,1);rr=np.load(ROOT/'data/routes.npz')
    im=field_map(ax);fig.colorbar(im,ax=ax,shrink=.65,label='GSI anomaly (nT; colours clipped)',extend='both');ax.set_title('All 180 random routes on the supplied survey')
    for r in routes.itertuples():
        p=rr[f'route_{r.route}'];ax.plot(p[:,1]/1000,p[:,2]/1000,lw=.65,alpha=.75,color=COL[r.regime])
    ax.scatter(sites.x0_m/1000,sites.y0_m/1000,c='black',marker='*',s=85,zorder=5)
    for s in sites.itertuples():ax.text(s.x0_m/1000+2,s.y0_m/1000,str(s.rank),fontsize=9)
    for i,reg in enumerate(REG):
        a=fig.add_subplot(right[i]);group=routes[(routes.regime==reg)&(routes.length_m==1000)]
        from scipy.ndimage import map_coordinates
        for r in group.itertuples():
            p=rr[f'route_{r.route}'];b=map_coordinates(Z,[(p[:,2]-Y[0])/100,(p[:,1]-X[0])/100],order=1)
            a.plot(p[:,0],b-b[0],color=COL[reg],alpha=.55,lw=1)
        a.set_title(f'{reg.capitalize()} starting-gradient third · all ten 1 km routes',fontsize=10)
        a.set_ylabel('Change (nT)');a.grid()
        if i==2:a.set_xlabel('Nominal distance (m)')
    fig.suptitle('Sampling covers weak and strong terrain; favourable sites are ranked separately from map features',fontsize=14)
    save(fig,'02_routes_and_features')

def tracking_figure(main):
    d=main[main.prior=='known_start'];fig,axes=plt.subplots(1,3,figsize=(12,4.7),sharey=True,layout='constrained')
    for ax,reg in zip(axes,REG):
        g=d[d.regime==reg]
        for key,label,c in [('dead_reckoning_endpoint_m','IMU only',COL['dr']),('endpoint_m','Magnetic + IMU',COL['mag'])]:
            b=g.groupby('length_m')[key];med=b.median().reindex(LEN);lo=b.quantile(.1).reindex(LEN);hi=b.quantile(.9).reindex(LEN)
            ax.plot(np.array(LEN)/1000,med,'o-',c=c,label=label);ax.fill_between(np.array(LEN)/1000,lo,hi,color=c,alpha=.12)
        ax.axvspan(0,1.35,color=COL['mag'],alpha=.055);ax.axvline(1.35,color='#aaa',ls=':',lw=1)
        ax.axhline(100,color='#999',lw=.8,ls='--');ax.set_yscale('log');ax.grid();ax.set_title(reg.capitalize());ax.set_xlabel('One-way route length (km)');ax.set_xticks([.5,1,2,3,4,5])
    axes[0].set_ylabel('Endpoint position error (m)');axes[0].legend(fontsize=9)
    fig.suptitle('Known launch: median error and 10–90% range across ten routes per category',fontsize=15)
    fig.supxlabel('Shaded distance: approximate normal out-and-back allowance with 60 s reserve. Longer routes are stress tests.',fontsize=9)
    save(fig,'03_known_start_vs_dead_reckoning')

def acquisition_figure(main):
    fig,axes=plt.subplots(1,3,figsize=(12,5.5),layout='constrained',sharey=True)
    for ax,prior in zip(axes,PRIORS[1:]):
        a=main[main.prior==prior];counts=np.zeros((3,6));errors=np.zeros((3,6))
        for i,reg in enumerate(REG):
            for j,length in enumerate(LEN):
                g=a[(a.regime==reg)&(a.length_m==length)];counts[i,j]=g.acquisition_distance_m.notna().sum();errors[i,j]=g.endpoint_m.median()/1000
        ax.imshow(counts,aspect='auto',vmin=0,vmax=10,cmap='YlGnBu');ax.set_xticks(range(6),['0.5','1','2','3','4','5']);ax.set_yticks(range(3),[x.capitalize() for x in REG]);ax.set_title(PLABEL[prior]);ax.set_xlabel('Path length (km)')
        for i in range(3):
            for j in range(6):ax.text(j,i,f'{int(counts[i,j])}/10\n{errors[i,j]:.1f} km',ha='center',va='center',fontsize=8,color='white' if counts[i,j]>5 else COL['ink'])
    fig.suptitle('Unknown launch: sustained verified acquisitions / ten trials',fontsize=15)
    fig.supxlabel('Second line: median endpoint error of the posterior mean. Diffuse posteriors are “no fix”.\nAcquisition: reported 95% radius ≤100 m and true error ≤100 m for 20 s. Zero of ten has Wilson 95% upper bound 28%.',fontsize=9)
    save(fig,'04_unknown_start_acquisition')

def site_figure(site,quiet,sites):
    r=sites.iloc[0];cx=r.x0_m/1000;cy=r.y0_m/1000
    fig,axes=plt.subplots(1,3,figsize=(13,4.8),layout='constrained');im=field_map(axes[0],[cx-.7,cx+1.9,cy-1.5,cy+.8],vlim=2500)
    fig.colorbar(im,ax=axes[0],shrink=.55,label='GSI anomaly (nT)',extend='both')
    chosen=1010;nom=trace(chosen,'nominal','known_start');q=trace(chosen,'quiet_target','known_start')
    axes[0].plot(nom[:,1]/1000,nom[:,2]/1000,'k',lw=2,label='True path')
    axes[0].plot(nom[:,3]/1000,nom[:,4]/1000,c=COL['mag'],lw=1.5,label='Flight37 scenario')
    axes[0].plot(q[:,3]/1000,q[:,4]/1000,c=COL['quiet'],lw=1.5,label='Quieter target')
    axes[0].plot(nom[:,6]/1000,nom[:,7]/1000,c=COL['dr'],lw=1.3,label='IMU only')
    axes[0].set_title('Map-ranked site · preselected first 1 km trial');axes[0].legend(fontsize=7)
    for tr,label,c in [(nom,'Flight37 scenario',COL['mag']),(q,'Quieter target',COL['quiet'])]:
        e=np.hypot(tr[:,3]-tr[:,1],tr[:,4]-tr[:,2]);axes[1].plot(tr[:,10],e,c=c,label=label)
        axes[1].plot(tr[:,10],tr[:,5],c=c,ls=':',alpha=.7)
    axes[1].plot(nom[:,10],np.hypot(nom[:,6]-nom[:,1],nom[:,7]-nom[:,2]),c=COL['dr'],label='IMU only')
    axes[1].axhline(100,c='#999',lw=.8);axes[1].set(title='Position errors; dotted lines = posterior radius',xlabel='Distance travelled (m)',ylabel='Horizontal error / radius (m)');axes[1].grid();axes[1].legend(fontsize=7)
    for offset,d,c,label in [(-.09,site,COL['mag'],'Flight37 scenario'),(.09,quiet,COL['quiet'],'Quieter target')]:
        b=d[d.prior=='known_start'].groupby('length_m').endpoint_m
        xx=np.arange(3)+offset
        med=b.median().reindex([500,1000,1250]);lo=b.quantile(.1).reindex([500,1000,1250]);hi=b.quantile(.9).reindex([500,1000,1250])
        axes[2].errorbar(xx,med,yerr=np.vstack([med-lo,hi-med]),fmt='o',capsize=4,color=c,label=label)
    axes[2].axhline(100,c='#999',lw=.8);axes[2].set_xticks([0,1,2],['0.5','1','1.25']);axes[2].set(title='All ten held-out trials per distance',xlabel='Nominal outbound distance (km)',ylabel='Endpoint error: median and 10–90% range (m)',yscale='log');axes[2].grid();axes[2].legend(fontsize=7)
    fig.suptitle('A favourable magnetic region helps; it does not establish reliable acquisition or return',fontsize=15)
    save(fig,'05_map_selected_region')

def sensitivity_figure(sens,main):
    names=['nominal','ideal_map','quiet_target','flight39_stress','height_minus60m','imu_half','imu_double','packet_1s','packet_2s']
    labels=['Flight37 / 5 s','Ideal map','Quieter target*','Flight39 stress','−60 m height stress','Half IMU bias','Double IMU bias','1 s packets','2 s packets']
    base=main[(main.rep==0)&(main.prior=='known_start')]
    d=pd.concat([base,sens[sens.prior=='known_start']],ignore_index=True)
    fig,axes=plt.subplots(1,2,figsize=(12,5.2),layout='constrained')
    data=[d.loc[d.scenario==name,'endpoint_m'].to_numpy() for name in names]
    bp=axes[0].boxplot(data,tick_labels=labels,patch_artist=True,showfliers=True)
    for patch in bp['boxes']:patch.set_facecolor('#bed6d4')
    axes[0].set_yscale('log');axes[0].tick_params(axis='x',rotation=50,labelsize=8);axes[0].set(title='Known start · all 18 predeclared sensitivity routes',ylabel='Endpoint error (m)');axes[0].grid(axis='y')
    data2=[d.loc[(d.scenario==name)&(d.length_m<=1000),'endpoint_m'].to_numpy() for name in names]
    bp=axes[1].boxplot(data2,tick_labels=labels,patch_artist=True,showfliers=True)
    for patch in bp['boxes']:patch.set_facecolor('#cdd4e8')
    axes[1].set_yscale('log');axes[1].tick_params(axis='x',rotation=50,labelsize=8);axes[1].set(title='Short-flight subset only · six routes per scenario',ylabel='Endpoint error (m)');axes[1].grid(axis='y')
    fig.suptitle('Sensitivity is substantial: no single optimistic noise or IMU assumption is the headline',fontsize=14)
    fig.supxlabel('*Quieter target is hypothetical. Ideal-map control still uses the measured-variation sensor scenario.\nBox: 25–75%; line: median; whiskers: 1.5 IQR. Packet tests use identical underlying raw inputs.',fontsize=9)
    save(fig,'06_sensitivity')

def closed_figure(closed):
    a=closed[(closed.regime=='map_selected')&(closed.length_m==1000)]
    fig,axes=plt.subplots(1,3,figsize=(12,4.6),layout='constrained')
    groups=[('nominal','dead_reckoning','IMU only',COL['dr']),('nominal','magnetic_INS','Flight37 + map',COL['mag']),('quiet_target','magnetic_INS','Quieter target + map',COL['quiet'])]
    rng=np.random.default_rng(5)
    for i,(scenario,controller,label,c) in enumerate(groups):
        d=a[(a.scenario==scenario)&(a.controller==controller)]
        for ax,key in zip(axes[:2],['outbound_miss_m','return_miss_m']):
            ax.scatter(i+rng.uniform(-.1,.1,len(d)),d[key],c=c,s=30,alpha=.8)
            ax.plot([i-.2,i+.2],[d[key].median()]*2,c=c,lw=3)
        k=int(d.round_trip_success_100m.sum());lo,hi=wilson(k,len(d))
        axes[2].bar(i,k/len(d)*100,color=c,width=.6)
        axes[2].errorbar(i,k/len(d)*100,yerr=[[100*(k/len(d)-lo)],[100*(hi-k/len(d))]],fmt='none',c=COL['ink'],capsize=4)
        axes[2].text(i,100*hi+3,f'{k}/{len(d)}',ha='center')
    for ax in axes:
        ax.set_xticks(range(3),[g[2] for g in groups],rotation=20,ha='right');ax.grid(axis='y')
    for ax,title in zip(axes[:2],['B miss when arrival was declared','Home distance at stop / deadline']):
        ax.set(title=title,ylabel='Horizontal distance (m)',yscale='log');ax.axhline(100,c='#888',ls='--',lw=.8)
    axes[2].set(title='Both legs ≤100 m; within 10 minutes',ylabel='Round-trip success (%)',ylim=(0,110))
    fig.suptitle('Closed-loop 1 km outward + return · map-selected site · ten held-out flights',fontsize=15)
    arrivals=[int(a[(a.scenario==s)&(a.controller==c)].outbound_miss_m.notna().sum()) for s,c,_,_ in groups]
    fig.supxlabel(f'B arrivals declared: IMU {arrivals[0]}/10; Flight37 {arrivals[1]}/10; quiet target {arrivals[2]}/10. Missing arrivals remain mission failures.\nCommands use estimated state only. Success bars: Wilson 95% intervals. Quiet target is hypothetical; no F450 capability is claimed.',fontsize=9)
    save(fig,'07_out_and_back')

def coordinate_sites(sites):
    crs=f'+proj=tmerc +lat_0={float(M["lat0"])} +lon_0={float(M["lon0"])} +k=1 +x_0=0 +y_0=0 +ellps=WGS84 +units=m'
    inv=Transformer.from_crs(crs,'EPSG:4326',always_xy=True)
    lon,lat=inv.transform(sites.x0_m.to_numpy(),sites.y0_m.to_numpy());d=sites.copy();d['longitude']=lon;d['latitude']=lat
    d.to_csv(ROOT/'results/site_coordinates.csv',index=False);return d

def measurement_figure(site):
    from scipy.ndimage import map_coordinates
    row=pd.read_csv(ROOT/'site_validation_routes.csv').query('route==1010').iloc[0]
    duration=int(np.ceil((row.length_m/5+10)/5))*5
    p=np.array([row.x0_m,row.y0_m]);v=np.zeros(2);positions=[]
    for tn in range(1,duration+1):
        speed=5*min(1.,tn/10.,max(0.,(duration-tn)/10.))
        frac=min(1.,max(0.,(tn-5)*5/row.length_m))
        angle=row.heading_rad+row.bend_rad*np.sin(2*np.pi*frac+row.phase)
        vn=speed*np.array([np.cos(angle),np.sin(angle)])
        p=p+.5*(v+vn);v=vn;positions.append(p.copy())
    positions=np.array(positions);a=trace(1010,'nominal','known_start');q=trace(1010,'quiet_target','known_start')
    assert np.allclose(positions[4::5],a[:,1:3])
    ideal=map_coordinates(Z,[(positions[:,1]-Y[0])/100,(positions[:,0]-X[0])/100],order=1).reshape(-1,5).mean(axis=1)
    out=pd.DataFrame(dict(t_s=a[:,0],distance_m=a[:,10],ideal_gsi_packet_nt=ideal,nominal_observation_nt=a[:,11],
                          nominal_true_measurement_error_nt=a[:,11]-ideal,quiet_target_observation_nt=q[:,11],
                          quiet_target_true_measurement_error_nt=q[:,11]-ideal))
    out.to_csv(ROOT/'results/example_measurements.csv',index=False)
    fig,axes=plt.subplots(2,2,figsize=(11.5,7.2),layout='constrained')
    axes[0,0].plot(a[:,10],ideal,color=COL['ink'],label='Ideal GSI value along hidden true path')
    axes[0,0].plot(a[:,10],a[:,11],'.-',color=COL['mag'],label='Simulated raw 5 s packets')
    axes[0,0].set(title='How the raw measurements are generated',xlabel='Distance (m)',ylabel='Anomaly after assumed core-field removal (nT)');axes[0,0].legend(fontsize=7);axes[0,0].grid()
    for tr,label,c in [(a,'Flight37 variation proxy',COL['mag']),(q,'Hypothetical quieter target',COL['quiet'])]:
        axes[0,1].plot(tr[:,10],tr[:,11]-ideal,color=c,label=label)
        axes[1,1].hist(tr[:,11]-ideal,bins=12,alpha=.45,color=c,label=label)
    axes[0,1].set(title='Hidden measurement error includes a persistent offset',xlabel='Distance (m)',ylabel='Observation − ideal GSI reading (nT)');axes[0,1].axhline(0,c='#999',lw=.8);axes[0,1].legend(fontsize=7);axes[0,1].grid()
    s=site[(site.length_m==1000)&(site.prior=='known_start')]
    axes[1,0].scatter(s.radius95_m,s.endpoint_m,c=COL['mag'],s=45)
    upper=max(s.radius95_m.max(),s.endpoint_m.max())*1.1
    axes[1,0].plot([0,upper],[0,upper],c='#999',ls='--',label='Error = reported radius')
    axes[1,0].axvline(100,c='#aaa',lw=.8);axes[1,0].axhline(100,c='#aaa',lw=.8)
    axes[1,0].set(title='Accuracy and claimed confidence are different',xlabel='Reported endpoint 95% radius (m)',ylabel='Actual endpoint error (m)',xlim=(0,upper),ylim=(0,upper));axes[1,0].legend(fontsize=7);axes[1,0].grid()
    axes[1,1].set(title='Error distribution of this one synthetic flight',xlabel='Raw observation − ideal reference (nT)',ylabel='Five-second packets');axes[1,1].legend(fontsize=7);axes[1,1].grid(axis='y')
    fig.suptitle('Generator audit · fixed first 1 km site trial · truth is used for checking, never as filter input',fontsize=14)
    save(fig,'08_measurements_and_error')

def html_table(d):return d.to_html(index=False,border=0,classes='table',float_format=lambda x:f'{x:,.1f}')

def main():
    expected={'main':720,'sensitivity':288,'audit':72,'site':120,'site_quiet_target':60,'closed_loop':180}
    tables={name:pd.read_csv(ROOT/'results'/f'{name}.csv') for name in expected}
    for name,n in expected.items():assert len(tables[name])==n,(name,len(tables[name]),n)
    m=tables['main'];s=tables['sensitivity'];a=tables['audit'];site=tables['site'];q=tables['site_quiet_target'];c=tables['closed_loop']
    speed_rows=[]
    for row in c.itertuples():
        tr=np.load(ROOT/'traces'/f'closed_{row.route}_{row.scenario}_{row.controller}.npz')['trace']
        speeds=np.linalg.norm(np.diff(tr[:,1:3],axis=0),axis=1)/5
        speed_rows.append(dict(route=row.route,scenario=row.scenario,controller=row.controller,
                               max_five_second_speed_m_s=float(speeds.max()),median_five_second_speed_m_s=float(np.median(speeds))))
    speed_table=pd.DataFrame(speed_rows);speed_table.to_csv(ROOT/'results/closed_loop_speed_audit.csv',index=False)
    routes=pd.read_csv(ROOT/'routes.csv');sites=coordinate_sites(pd.read_csv(ROOT/'selected_sites.csv'))
    combined=pd.concat([m,s,site,q],ignore_index=True);agg=aggregate(combined);agg.to_csv(ROOT/'results/aggregated.csv',index=False)
    audit=a.merge(m,on=['route','prior','scenario'],suffixes=('_audit','_main'))
    audit['endpoint_delta_m']=audit.endpoint_m_audit-audit.endpoint_m_main
    audit['fix_changed']=audit.good_fix_at_end_audit!=audit.good_fix_at_end_main
    audit.to_csv(ROOT/'results/audit_comparison.csv',index=False)
    consistency=[]
    for route in routes[routes.rep==0].route:
        x=trace(route,'packet_1s','known_start');y=trace(route,'nominal','known_start')
        assert np.allclose(x[4::5,1:3],y[:,1:3]) and np.allclose(x[4::5,6:8],y[:,6:8])
        assert np.allclose(x[:,11].reshape(-1,5).mean(axis=1),y[:,11])
        for prior in PRIORS[1:]:
            t=trace(route,'nominal',prior)
            assert np.allclose(t[:,[0,1,2,6,7,10,11]],y[:,[0,1,2,6,7,10,11]])
        consistency.append(int(route))
    (ROOT/'results/checks.json').write_text(json.dumps(dict(packet_replay_exact_routes=consistency,
        prior_comparison_identical_truth_imu_and_magnetic_inputs=True,all_expected_trial_counts=True,
        gaussian_packet_covariance_monte_carlo='PASS: run.py check',
        estimator_has_no_truth_parameters='Checked engine.Filter API; only noisy inputs and declared priors'),indent=2))
    noise_figure();route_figure(routes,sites);tracking_figure(m);acquisition_figure(m);site_figure(site,q,sites);sensitivity_figure(s,m);closed_figure(c);measurement_figure(site)
    unknown=m[m.prior!='known_start'];selected=site[(site.prior=='known_start')&(site.length_m==1000)]
    selectedq=q[(q.prior=='known_start')&(q.length_m==1000)]
    closed=c[(c.regime=='map_selected')&(c.length_m==1000)]
    cn=closed[(closed.scenario=='nominal')&(closed.controller=='magnetic_INS')]
    cq=closed[(closed.scenario=='quiet_target')&(closed.controller=='magnetic_INS')]
    dr=closed[(closed.scenario=='nominal')&(closed.controller=='dead_reckoning')]
    key=dict(random_routes=180,open_loop_trials=720,sensitivity_trials=288,numerical_audit_trials=72,
             site_trials=180,closed_loop_trials=180,unknown_start_sustained_acquisitions=int(unknown.acquisition_distance_m.notna().sum()),
             unknown_start_trials=len(unknown),unknown_start_any_false_fix_trials=int(unknown.any_false_fix.sum()),
             selected_site_latitude=float(sites.iloc[0].latitude),selected_site_longitude=float(sites.iloc[0].longitude),
             site_1km_known_start_median_endpoint_m=float(selected.endpoint_m.median()),
             site_1km_known_start_dr_median_endpoint_m=float(selected.dead_reckoning_endpoint_m.median()),
             site_1km_quiet_target_median_endpoint_m=float(selectedq.endpoint_m.median()),
             site_1km_nominal_roundtrip_success_count=int(cn.round_trip_success_100m.sum()),
             site_1km_quiet_roundtrip_success_count=int(cq.round_trip_success_100m.sum()),
             site_1km_roundtrip_trials_per_scenario=len(cn),
             site_1km_nominal_B_median_m=float(cn.outbound_miss_m.median()),site_1km_nominal_return_median_m=float(cn.return_miss_m.median()),
             site_1km_nominal_B_arrivals=int(cn.outbound_miss_m.notna().sum()),site_1km_nominal_estimated_missions_completed=int(cn.completed_estimated_mission.sum()),
             site_1km_quiet_B_arrivals=int(cq.outbound_miss_m.notna().sum()),site_1km_quiet_estimated_missions_completed=int(cq.completed_estimated_mission.sum()),
             site_1km_quiet_B_median_m=float(cq.outbound_miss_m.median()),site_1km_quiet_return_median_m=float(cq.return_miss_m.median()),
             site_1km_dr_B_median_m=float(dr.outbound_miss_m.median()),site_1km_dr_return_median_m=float(dr.return_miss_m.median()),
             audit_fix_status_changed_count=int(audit.fix_changed.sum()),audit_comparisons=len(audit),
             audit_endpoint_difference_median_abs_m=float(audit.endpoint_delta_m.abs().median()),
             empirical_sensor_model='Proxy from observed field variation, not identified intrinsic noise',
             high_quality_configuration_demonstrated=False)
    (ROOT/'results/summary.json').write_text(json.dumps(key,indent=2))
    end=m[m.prior=='known_start'].groupby('length_m').agg(trials=('route','size'),magnetic_m=('endpoint_m','median'),imu_only_m=('dead_reckoning_endpoint_m','median'),
          error_within_100m=('endpoint_m',lambda x:int((x<=100).sum())),mean_95pct_containment=('coverage95','mean')).reset_index()
    end['mean_95pct_containment_percent']=end.pop('mean_95pct_containment')*100
    end.to_csv(ROOT/'results/known_start_by_length.csv',index=False)
    global_summary=unknown.groupby('prior').agg(trials=('route','size'),sustained_acquisitions=('acquisition_distance_m','count'),
          any_false_concentration=('any_false_fix','sum'),mean_95pct_containment=('coverage95','mean')).reset_index()
    global_summary['prior']=global_summary.prior.map(PLABEL)
    global_summary['mean_95pct_containment_percent']=global_summary.pop('mean_95pct_containment')*100
    integrity=m.groupby('prior').agg(trials=('route','size'),mean_time_fraction_inside_95pct_radius=('coverage95','mean'),
        any_false_concentration_trials=('any_false_fix','sum'),correct_concentrated_final_trials=('good_fix_at_end','sum')).reset_index()
    integrity.to_csv(ROOT/'results/integrity.csv',index=False)
    roundtable=closed.groupby(['scenario','controller']).agg(trials=('route','size'),median_B_miss_m=('outbound_miss_m','median'),
          median_return_miss_m=('return_miss_m','median'),B_not_declared=('outbound_miss_m',lambda v:int(v.isna().sum())),
          estimated_mission_completed=('completed_estimated_mission','sum'),roundtrip_successes=('round_trip_success_100m','sum')).reset_index()
    budget=pd.DataFrame([dict(outbound_km=L/1000,one_way_min=(L/5+10+60)/60,out_and_back_min=(2*(L/5+10)+60)/60,
                        normal_return_possible=bool(2*(L/5+10)+60<=600),hard_return_possible=bool(2*(L/5+10)+60<=720)) for L in [500,1000,1250,1500,2000,3000,4000,5000]])
    budget.to_csv(ROOT/'results/endurance.csv',index=False)
    imgs=[('01_noise_and_averaging','Noise and compression'),('02_routes_and_features','Random routes and map features'),('03_known_start_vs_dead_reckoning','Known-start tracking'),
          ('04_unknown_start_acquisition','Unknown-start acquisition'),('05_map_selected_region','Map-selected region'),('06_sensitivity','Sensitivity tests'),('07_out_and_back','Closed-loop navigation and return'),('08_measurements_and_error','Synthetic readings and confidence audit')]
    figure_html=''.join(f'<section id="figure{i+1}"><h2>{title}</h2><a href="figures/{name}.png"><img src="figures/{name}.png" alt="{title}"></a><p class="downloads"><a href="figures/{name}.svg">Vector SVG</a> · <a href="figures/{name}.png">PNG</a></p></section>' for i,(name,title) in enumerate(imgs))
    document=f'''<!doctype html><html lang="en"><meta charset="utf-8"><meta name="viewport" content="width=device-width, initial-scale=1"><title>Short-flight magnetic navigation | 1 Dec 2026</title>
<style>body{{margin:0;background:#fbfaf7;color:#24344a;font:16px/1.65 system-ui,sans-serif}}main{{max-width:1180px;padding:45px 28px;margin:auto}}h1{{font-size:38px;line-height:1.15;max-width:950px}}h2{{font-size:25px;margin-top:48px}}p{{max-width:1000px}}.eyebrow{{font-size:12px;letter-spacing:2px;text-transform:uppercase;color:#167f83}}.callout{{border-left:5px solid #c26d32;padding:15px 22px;background:#f3eee5}}.cards{{display:grid;grid-template-columns:repeat(auto-fit,minmax(210px,1fr));gap:14px}}.card{{padding:18px;background:#eff3f2;border-radius:6px}}.card strong{{display:block;font-size:27px}}img{{width:100%;height:auto}}a{{color:#167f83}}table{{border-collapse:collapse;width:100%;font-size:13px;display:block;overflow:auto}}th,td{{border-bottom:1px solid #d8dcd9;padding:9px 12px;text-align:left;white-space:nowrap}}th{{background:#eef1ef}}pre{{white-space:pre-wrap;background:#eef1ef;padding:18px;font-size:13px}}.downloads,.small{{font-size:13px;color:#586576}}section{{border-top:1px solid #d8dcd9;margin-top:35px}}code{{font-size:.9em}}nav a{{margin-right:16px}}</style><main>
<div class="eyebrow">Simulation study · GSI Block-8 · measured-flight error proxy · 1 December 2026</div>
<h1>Can a short F450 flight find its position from magnetic anomalies?</h1>
<div class="callout"><b>This configuration has not demonstrated a reliable ≤100 m position-and-return capability.</b> The map-selected site improves known-start tracking, but the measured-variation scenario does not reliably acquire an unknown start or return accurately. These are conditional simulation results, not flight validation and not a proof that every possible map matcher fails.</div>
<p>180 frozen random paths × four starting-position priors; 288 sensitivity trials; 72 numerical-audit trials; 180 held-out favourable-site trials; and 180 closed-loop flights. All outcomes, including failures, are retained.</p>
<div class="cards"><div class="card"><strong>{key['unknown_start_sustained_acquisitions']}/{key['unknown_start_trials']}</strong>verified unknown-start acquisitions<br><small>Repeated prior tests on the same 180 routes; not independent regions.</small></div>
<div class="card"><strong>{key['site_1km_known_start_median_endpoint_m']:.0f} m</strong>median 1 km endpoint error<br><small>Known launch, favourable site, Flight37 proxy; IMU-only {key['site_1km_known_start_dr_median_endpoint_m']:.0f} m.</small></div>
<div class="card"><strong>{key['site_1km_nominal_roundtrip_success_count']}/10</strong>successful 1 km out-and-back<br><small>Both B and home within 100 m; 10 min total budget.</small></div>
<div class="card"><strong>{key['site_1km_quiet_roundtrip_success_count']}/10</strong>same mission with quieter target<br><small>Hypothetical noise reduction; not measured sustained performance.</small></div></div>
<nav><a href="#figure1">Noise</a><a href="#figure3">Tracking</a><a href="#figure4">Acquisition</a><a href="#figure7">Return</a><a href="#methods">Methods</a><a href="#data">Data</a></nav>
<h2>What can be concluded</h2>
<p><b>More data alone is insufficient.</b> Native quiet first differences are about {N['quiet_first_difference_sigma_nt']:.0f} nT, but the full corrected Flight37 scatter is {N['flight37']['observed_native_sd_nt']:.0f} nT. Slow interference, calibration uncertainty and genuine changing ambient field cannot be separated without an independent reference. The simulation therefore uses an explicitly conservative empirical variation model, not a claimed intrinsic sensor specification.</p>
<p><b>Known launch and a favourable region help.</b> At the selected site, nominal 1 km tracking ends with median {key['site_1km_known_start_median_endpoint_m']:.0f} m error versus {key['site_1km_known_start_dr_median_endpoint_m']:.0f} m for the same-path IMU-only replay. That is an improvement, not reliable 100 m accuracy. The quieter target yields {key['site_1km_quiet_target_median_endpoint_m']:.0f} m median; medians hide failures, so all ten trials and posterior radii are shown.</p>
<p><b>Return is a separate test.</b> For the selected 1 km outward mission, nominal magnetic/inertial navigation declares arrival at B in only {key['site_1km_nominal_B_arrivals']}/10 trials; among those, the median true B miss is {key['site_1km_nominal_B_median_m']:.0f} m. Only {key['site_1km_nominal_estimated_missions_completed']}/10 finish the estimated round trip before the deadline. Median distance from home at stop/deadline is {key['site_1km_nominal_return_median_m']:.0f} m across all ten. The quieter target declares B arrival in {key['site_1km_quiet_B_arrivals']}/10, with median B miss {key['site_1km_quiet_B_median_m']:.0f} m and stop/deadline home distance {key['site_1km_quiet_return_median_m']:.0f} m. The simulated controller receives no true position or velocity.</p>
<p><b>No reliable global fix was established by this filter.</b> Full-survey, 50 km and 10 km priors are tested separately. A broad or multimodal posterior is “no fix”; its mean is not a valid localisation. Finite particles can lose modes, so lack of acquisition is not an information-theoretic impossibility result. Particle doubling changed the final correct-concentration flag in {key['audit_fix_status_changed_count']}/{key['audit_comparisons']} audited comparisons.</p>
{figure_html}
<section><h2>Distance and endurance</h2><p>User limits: 5 m/s, normally 10 minutes, hard maximum 12 minutes, preferably returning in that time. A 60 s takeoff/landing/margin allowance is assumed. Simple constant-speed planning gives about 1.35 km outward normally or 1.65 km at the hard limit; explicit acceleration/deceleration in the simulation slightly reduces these. A 0.5–1 km outward trial is the practical initial target. No energy/airframe model verifies endurance.</p>{html_table(budget)}</section>
<section><h2>Known-start error across all random routes</h2><p>Thirty routes per length. These are same-path comparisons using identical noisy inertial inputs; individual CSV rows give RMSE, 95th-percentile error, posterior radius and containment. Some long paths exceed both flight limits.</p>{html_table(end)}</section>
<section><h2>Unknown-start integrity</h2><p>The counts below pool all lengths. Acquisition requires twenty seconds of both a small reported posterior and correct true position, with truth used only by the scorer. Initial heading has a 3° uncertainty assumption; completely unknown heading is not tested. “Any false concentration” counts a trial containing a reported radius ≤100 m with actual error >100 m.</p>{html_table(global_summary)}</section>
<section><h2>Closed-loop selected-site 1 km missions</h2><p>A B arrival is declared from the estimated state; its true miss and the true home miss are measured afterwards. Failure to complete within the deadline remains a failure. Quieter-target results cannot be attributed to the present hardware.</p>{html_table(roundtable)}</section>
<section><h2>Candidate regions</h2><p>Five regions were selected exclusively from map information before any navigation result. Only rank 1 received the held-out flight study. Its start is approximately <b>{sites.iloc[0].latitude:.4f}° N, {sites.iloc[0].longitude:.4f}° E</b>. These are mathematical map candidates; access, terrain, local interference and flight-height field agreement have not been checked. The score favours changing gradient directions and curvature, rather than just a large straight slope. Coordinates are not proposed operational flight instructions.</p>{html_table(sites[['rank','latitude','longitude','weak_axis_information','strong_axis_information']])}</section>
<section id="methods"><h2>Model and controls</h2><pre>Observed anomaly = mean of GSI field along the moving path
                 + fixed spatial map discrepancy
                 + unknown flight-constant scalar offset
                 + fast and slow correlated variation
                 + rapid white component.

Bayesian state: horizontal position, velocity, accelerometer biases,
               yaw error/bias, bounded effective gravity leakage;
               magnetic offset and correlated errors are marginalised.

Filter input:  noisy IMU acceleration + yaw, averaged magnetic values,
               reference map, declared initial-position prior.
Scoring only:  true position, velocity, actual biases, actual spatial discrepancy.</pre>
<p>Nominal sensor scenario: OU standard deviations {N['flight37']['ou_sigma_nt'][0]:.1f}/{N['flight37']['ou_sigma_nt'][1]:.1f} nT at fixed 5/60 s timescales, fitted to Flight37 one-second semivariances. A 500 nT flight-constant offset prior is assumed. The fitted stationary model is conservative and its long-run SD need not equal the finite record SD. Flight37 is only about 310 airborne seconds; extrapolation to longer routes is unverified. Flight39 stress extrapolates only 28 seconds. The quiet target uses 25/50 nT OU components and is hypothetical.</p>
<p>True map mismatch is an independent fixed 100 nT-RMS Gaussian spatial field with 300 m lengthscale; the filter approximates it by an along-track OU component. Revisit correlation is not represented exactly, including on return legs. Ideal-map, height-mismatch, Flight39, half/double IMU bias, quiet-target and packet-size sensitivity tests are included. The −60 m height stress is first-order derivative × height change, not a validated near-ground field model.</p>
<p>The 100 m numerical map is a reprojection of a 37.5 m gradient-enhanced GSI raster from nominally 80 m draped survey lines spaced 300 m. It is not a measured map at the approximately 3 m F450 flight height. Neither interpolation nor error averaging proves metre-scale ground-truth accuracy. The anomaly model assumes reference/core-field removal; absolute sensor gain remains unvalidated.</p>
<p>Motion is an attitude-stabilised planar inertial model. Representative MPU6000 white noise is from the <a href="https://product.tdk.com/system/files/dam/doc/product/sensor/mortion-inertial/imu/data_sheet/mpu-6000-datasheet1.pdf">manufacturer datasheet</a>: acceleration ASD 400 µg/√Hz; gyro ASD 0.005°/s/√Hz. Actual board IMU identity and post-calibration drift are unverified. Residual body bias and effective gravity leakage each have assumed 0.02 m/s² SD per axis; leakage correlation is 60 s. Initial yaw SD is 3°; yaw gyro-bias SD is 0.01°/s. This is not measured F450 position drift or a full 6DOF Pixhawk emulator. <a href="https://ardupilot.org/copter/docs/common-non-gps-navigation-landing-page.html">ArduPilot documents the limits of IMU-only horizontal navigation</a>. Absolute DR comparisons use the known-launch cases only; DR columns in unknown-prior raw rows are explicitly a counterfactual known-launch replay.</p>
<p>Five 1 s synthetic sub-readings become one causal 5 s packet, with the map averaged over each particle’s predicted moving path. Correlated-average and end-state covariance are handled analytically and Monte Carlo checked. Packet tests replay identical physical paths, noise and measurements. Ten minutes provides roughly 25,000 native disjoint pairs, not a million; a million pairs at this rate would take about 6.6 hours. A five-second mean represents roughly 210 pairs across 25 m of nominal travel.</p>
<p>For closed-loop tests, 5 m/s is the commanded speed. Actual speed can depart from it when navigation drifts; the largest five-second mean speed in these trials was {speed_table.max_five_second_speed_m_s.max():.1f} m/s. The plant is an ideal bounded-acceleration model with disturbances, without aerodynamic drag, energy or full airframe dynamics. These controller trials test feedback interactions and deadline failure, not physical F450 flight performance or endurance. Actual distances and speed diagnostics are retained.</p>
<p>Particle counts: 8,192 known-start, 16,384 on 10 km tiles, 32,768 on 50 km tiles, 131,072 over the full valid survey (~38,700 km²). The 18 audit routes use double counts and a fresh particle seed. Sparse modes, regularisation and assumed error covariances limit confidence. No real-time performance on the Pi/Pixhawk is established. Small samples give wide Monte Carlo uncertainty; the selected region is intentionally favourable and does not represent the whole block. The 100 m criterion is an illustrative benchmark, not a military requirement or validated integrity standard. Site results are conditional on one frozen spatial-error realisation. Causal yaw/current interference and its transfer from a near-ground hover to forward flight have not been identified.</p>
<h2>What to validate next</h2><p>Use a known-launch 0.5–1 km outbound test with an independent position reference retained only for scoring. Check map agreement at the actual flight height and measure stationary/controlled-motion sensor drift before claiming a noise model. Record raw IMU and reference motion to identify residual inertial bias. Then rerun this frozen benchmark. Better horizontal-motion aiding, better interference control, or a local reference map may help, but no improvement is credited until measured and tested. The present study supports further experiments; it does not support an operational navigation claim.</p></section>
<section id="data"><h2>Files and reproducibility</h2><p><a href="PROTOCOL.json">Frozen protocol</a> · <a href="README.txt">Detailed method and reproduction commands</a> · <a href="data/noise_model.json">Measured-variation fit</a> · <a href="results/summary.json">Key results</a> · <a href="results/aggregated.csv">Aggregated results</a> · <a href="results/main.csv">All 720 main trials</a> · <a href="results/sensitivity.csv">Sensitivity trials</a> · <a href="results/closed_loop.csv">Closed-loop trials</a> · <a href="results/audit_comparison.csv">Numerical audit</a> · <a href="results/checks.json">Verification</a> · <a href="provenance.json">Source hashes</a> · <a href="review_bundle.zip">Review bundle</a></p><p class="small">Code: prepare.py, engine.py, run.py, make_report.py. Individual full-rate filtered traces are in traces/. All previous calibration and navigation studies remain unchanged. Superseded pilot_constant_accel results are excluded from every table and conclusion.</p></section>
</main></html>'''
    (ROOT/'report.html').write_text(document)
    files=[ROOT/'PROTOCOL.json',ROOT/'routes.csv',ROOT/'selected_sites.csv',ROOT/'site_validation_routes.csv',ROOT/'data/noise_model.json',ROOT/'data/map.npz']
    files.extend(PARENT/'interference_study/calibration_0038/results/revised_calibration'/n for n in ['model.json','flight_37_corrected_native.csv','flight_39_corrected_native.csv','bootstrap_parameters.npz'])
    files.extend(ROOT/n for n in ['prepare.py','engine.py','run.py','make_report.py'])
    provenance={str(p):hashlib.sha256(p.read_bytes()).hexdigest() for p in files}
    (ROOT/'provenance.json').write_text(json.dumps(provenance,indent=2))
    with zipfile.ZipFile(ROOT/'review_bundle.zip','w',zipfile.ZIP_DEFLATED) as bundle:
        for p in [ROOT/'report.html',ROOT/'README.txt',ROOT/'PROTOCOL.json',ROOT/'provenance.json',ROOT/'routes.csv',ROOT/'selected_sites.csv',ROOT/'site_validation_routes.csv',ROOT/'data/noise_model.json',
                  *[ROOT/n for n in ['prepare.py','engine.py','run.py','make_report.py']],*sorted((ROOT/'figures').glob('*')),*sorted((ROOT/'results').glob('*.csv')),ROOT/'results/summary.json',ROOT/'results/checks.json']:
            if p.name.startswith('pilot') or p.name.startswith('main_'):continue
            bundle.write(p,p.relative_to(ROOT))
    print(json.dumps(key,indent=2));print('Published',ROOT/'report.html')

if __name__=='__main__':main()
