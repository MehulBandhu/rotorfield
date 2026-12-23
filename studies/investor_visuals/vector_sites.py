"""Regenerate the three-site comparison with local offsets, no flight coordinates.
Run without arguments to check and plot the published tables.
To rebuild them from the study checkout, pass --sources POINTS_NPZ PPM0009_CSV.
POINTS_NPZ is the district survey archive built by newsurvey/scripts/ns01_read.py.
"""
from pathlib import Path
import argparse
from datetime import datetime, timezone
import inspect
import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[2]
E = ROOT/'docs/evidence'
R = ROOT/'studies/interference_study/flights_0044_0047'
TABLE = E/'vector-sites.csv'
GRID = E/'ppm-ground-grid.csv'

def extract(survey_file, ppm_file):
    import ppigrf
    from pyproj import Geod
    geod = Geod(ellps='WGS84')
    coeff = Path(inspect.getfile(ppigrf)).parent/'IGRF14.shc'
    assert coeff.read_text().startswith('# IGRF 14')
    sites = pd.read_csv(E/'flight44-47-sites.csv').query('qualifies').reset_index(drop=True)
    assert list(sites.flight)==[44,45,47]
    samples = pd.read_csv(E/'flight44-47-high-altitude-samples.csv')
    archive = np.load(survey_file,allow_pickle=False)
    survey = pd.DataFrame({k:archive[k] for k in ('ds','gid','lon','lat','obs','igrf','anom')})
    survey = survey[survey.ds.isin(['Bangalore','Bengaluru Rural'])].copy()
    assert len(survey)==1219
    np.testing.assert_allclose(survey.obs-survey.igrf,survey.anom,atol=2e-6,rtol=0)
    ppm = pd.read_csv(ppm_file).iloc[8:59]
    assert len(ppm)==51 and (ppm.ok==1).all()
    np.testing.assert_allclose(np.r_[ppm.field_nT.iloc[:2].mean(),ppm.field_nT.iloc[2:]],
                               pd.read_csv(GRID).field_nT,atol=1e-6,rtol=0)
    loc = ppm.query('fix>0')
    assert len(loc)==16
    def offset(lon,lat):
        az,_,distance = geod.inv(sites.longitude[0],sites.latitude[0],lon,lat)
        return distance*np.sin(np.radians(az)),distance*np.cos(np.radians(az))
    rows=[]
    for label,site in zip('ABC',sites.itertuples()):
        flight = site.flight
        win = samples.query('flight==@flight')
        assert len(win)==site.n==81
        np.testing.assert_allclose(win.native_corrected_total_nt.mean(),site.tl_mean_nt,rtol=0,atol=1e-6)
        # Follow the original check_igrf.py for the exact two-second windows used here.
        flight_dir = R/'input'/f'flight_{flight:04d}'/'mav'
        native = pd.read_csv(R/'results'/f'flight_{flight}_native.csv')
        sub = native[native.t.between(site.start_s,site.end_s,inclusive='left')]
        np.testing.assert_allclose(sub.t,win.t,atol=1e-6,rtol=0)
        gps = pd.read_csv(flight_dir/'GPS_RAW_INT.csv').drop_duplicates('time_usec')
        gps = gps[(gps.fix_type>=3)&(gps.alt_ellipsoid!=0)&gps.t_mono.between(sub.t_mono.min(),sub.t_mono.max())]
        assert len(gps)>=5
        alt_km = gps.alt_ellipsoid.median()/1e6
        clock = pd.read_csv(flight_dir/'SYSTEM_TIME.csv').query('time_unix_usec > 1e15')
        mid = sub.t_mono.median()
        assert clock.t_mono.min()<mid<clock.t_mono.max()
        stamp = np.interp(mid,clock.t_mono,clock.time_unix_usec/1e6)
        date = datetime.fromtimestamp(stamp,timezone.utc).replace(tzinfo=None)
        lon,lat = site.longitude,site.latitude
        main = np.linalg.norm(ppigrf.igrf(lon,lat,alt_km,date,coeff_fn=str(coeff)))
        _,_,dist = geod.inv(np.full(len(survey),lon),np.full(len(survey),lat),survey.lon.values,survey.lat.values)
        st = survey.iloc[dist.argmin()]
        east,north = offset(lon,lat)
        se,sn = offset(st.lon,st.lat)
        ppm_dist = geod.inv(lon,lat,loc.lon.median(),loc.lat.median())[2]
        anomaly = site.tl_mean_nt-main
        rows.append(dict(site=label,calibration_flight=flight==47,pairs=site.n,clearance_m=site.height_m,
                         east_m=east,north_m=north,drone_nt=site.tl_mean_nt,drone_sd_nt=site.tl_sd_nt,
                         igrf14_nt=main,drone_anomaly_nt=anomaly,station_gid=int(st.gid),
                         station_east_m=se,station_north_m=sn,station_distance_m=dist.min(),
                         land_nt=st.obs,land_reference_nt=st.igrf,land_anomaly_nt=st.anom,
                         drone_minus_land_anomaly_nt=anomaly-st.anom,ppm_grid_distance_m=ppm_dist))
    pd.DataFrame(rows).to_csv(TABLE,index=False,float_format='%.6f')

def verify():
    d=pd.read_csv(TABLE)
    assert list(d.site)==['A','B','C'] and list(d.calibration_flight)==[False,False,True]
    assert d.station_gid.nunique()==2 and d.pairs.sum()==243
    for a,b in [(d.drone_nt-d.igrf14_nt,d.drone_anomaly_nt),
                (d.land_nt-d.land_reference_nt,d.land_anomaly_nt),
                (d.drone_anomaly_nt-d.land_anomaly_nt,d.drone_minus_land_anomaly_nt)]:
        np.testing.assert_allclose(a,b,atol=3e-6,rtol=0)
    grid = pd.read_csv(GRID).field_nT
    match = d.loc[d.ppm_grid_distance_m.idxmin()]
    print(d.round(2).T)
    print('PPM',grid.mean(),'nearest site',match.site,'total field difference',match.drone_nt-grid.mean())
    return d

def draw(d):
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    bg,fg,tick,grid = '#0d1117','#e4edf6','#b6c6d6','#273444'
    blue,red = '#88b9ec','#ec9488'
    plt.rcParams.update({'font.family':'DejaVu Sans','mathtext.fontset':'dejavusans'})
    fig=plt.figure(figsize=(12,5.2),facecolor=bg)
    plan=fig.add_axes([.10,.16,.305,.79],facecolor=bg)
    fields=fig.add_axes([.515,.16,.457,.79],facecolor=bg)
    for ax in plan,fields:
        ax.set_axisbelow(True)
        ax.grid(True,lw=.66,color=grid,axis='x' if ax is fields else 'both')
        for edge in ax.spines.values(): edge.set_visible(False)
        ax.tick_params(length=0,pad=7,labelsize=12.5,colors=tick)
    plan.set_aspect('equal')
    plan.set(xlim=(-300,1100),ylim=(-1230,450),xticks=[0,400,800],yticks=[-1200,-800,-400,0,400])
    plan.set_xlabel('E (m)',labelpad=7,color=fg,fontsize=13)
    plan.set_ylabel('N (m)',labelpad=6,color=fg,fontsize=13)
    fields.set(xlim=(-8,292),ylim=(-.52,2.52),xticks=[0,50,100,150,200,250],yticks=[2,1,0])
    fields.set_yticklabels(d.site,color=fg,fontsize=14,fontweight='normal')
    fields.set_xlabel(r'$F - F_{\mathrm{ref}}$ (nT)',color=fg,fontsize=13,labelpad=7)
    for i,r in d.iterrows():
        plan.plot([r.east_m,r.station_east_m],[r.north_m,r.station_north_m],ls=(0,(2.2,2.6)),
                  lw=1.4,c='#778ca3',zorder=2)
        plan.plot(r.east_m,r.north_m,'o',mfc=blue,mec=bg,mew=1.3,ms=11,zorder=4)
        plan.annotate(r.site,(r.east_m,r.north_m),xytext=((-16,-6),(-16,6),(17,3))[i],
                      ha='center',va='center',color=fg,fontsize=14,weight='normal',textcoords='offset points')
        level=2-i
        for x,y,color,style in [(r.drone_anomaly_nt,level+.115,blue,'o'),
                                (r.land_anomaly_nt,level-.115,red,'D')]:
            fields.plot([0,x],[y,y],lw=2.3,color=color,alpha=.7,solid_capstyle='butt')
            fields.plot(x,y,marker=style,mfc=color,mec=bg,mew=1.2,ms=11 if style=='o' else 10,zorder=4)
    stations=d.drop_duplicates('station_gid')
    plan.plot(stations.station_east_m,stations.station_north_m,'D',mfc=red,mec=bg,mew=1.2,ms=10,zorder=4)
    fig.savefig(ROOT/'docs/assets/vector-sites.png',dpi=200)
    plt.close(fig)

if __name__=='__main__':
    options=argparse.ArgumentParser(description=__doc__)
    options.add_argument('--sources',type=Path,nargs=2)
    args=options.parse_args()
    if args.sources: extract(*args.sources)
    draw(verify())
