"""IGRF14 main-field check at selected high lower-motion windows; no model refit."""
from pathlib import Path
from datetime import datetime,timezone
import hashlib,inspect,json
import numpy as np
import pandas as pd
import ppigrf

ROOT=Path(__file__).resolve().parent;O=ROOT/'reference_check';O.mkdir(exist_ok=True)
package=json.loads((ROOT/'results/calibration_package.json').read_text())
c=package['baseline_38'];e=package['selected_residual_47'];rows=[]
coefficient=Path(inspect.getfile(ppigrf)).parent/'IGRF14.shc'
assert coefficient.read_text().startswith('# IGRF 14')
for n,lo,hi in [(44,158.,162.),(47,174.,176.)]:
 d=pd.read_csv(ROOT/f'results/flight_{n}_native.csv');s=d[d.t.between(lo,hi,inclusive='left')]
 assert len(s)>=65 and s[['latitude','longitude','height_m']].notna().all().all()
 g=pd.read_csv(ROOT/f'input/flight_{n:04d}/mav/GPS_RAW_INT.csv').drop_duplicates('time_usec')
 g=g[(g.fix_type>=3)&(g.alt_ellipsoid!=0)]
 g=g[g.t_mono.between(s.t_mono.min(),s.t_mono.max())]
 assert len(g)>=5
 sys=pd.read_csv(ROOT/f'input/flight_{n:04d}/mav/SYSTEM_TIME.csv')
 sys=sys[sys.time_unix_usec>1e15]
 mid=float(s.t_mono.median());assert sys.t_mono.min()<mid<sys.t_mono.max()
 utc=float(np.interp(mid,sys.t_mono,sys.time_unix_usec/1e6))
 date=datetime.fromtimestamp(utc,timezone.utc).replace(tzinfo=None)
 metadata=json.loads((ROOT/f'input/flight_{n:04d}/meta.json').read_text())
 pi_utc=metadata['start_t_wall']+mid-metadata['start_t_mono']
 lat=float(s.latitude.median());lon=float(s.longitude.median());h=float(g.alt_ellipsoid.median()/1e6)
 east,north,up=[float(x.item()) for x in ppigrf.igrf(lon,lat,h,date,coeff_fn=str(coefficient))]
 F=float(np.linalg.norm([north,east,up]));H=float(np.hypot(north,east))
 v=(s[['bx_ut','by_ut','bz_ut']].to_numpy()-np.array(c['offset_ut']))@np.array(c['matrix']).T
 u=v/np.linalg.norm(v,axis=1)[:,None];x,y,z=u.T
 X=np.column_stack([u,40*(x*x-z*z),40*(y*y-z*z),80*x*y,80*x*z,80*y*z])
 values=1000*np.linalg.norm(v,axis=1)-(X-e['reference_feature_mean'])@np.array(e['coefficients'])
 # Small date/height uncertainties cannot explain the measured cross-site discrepancy.
 F100=float(np.linalg.norm([a.item() for a in ppigrf.igrf(lon,lat,h+.1,date,coeff_fn=str(coefficient))]))
 Fsameday=float(np.linalg.norm([a.item() for a in ppigrf.igrf(lon,lat,h,datetime(2026,12,3),coeff_fn=str(coefficient))]))
 rows.append(dict(flight=n,start_s=lo,end_s=hi,utc=date.isoformat()+'Z',
   pi_wall_utc=datetime.fromtimestamp(pi_utc,timezone.utc).isoformat(),controller_minus_pi_wall_s=utc-pi_utc,
   latitude=lat,longitude=lon,lidar_agl_m=float(s.height_m.median()),gps_ellipsoid_m=h*1000,
   gps_msl_m=float(g.alt.median()/1000),gps_vertical_accuracy_m=float(g.v_acc.median()/1000),
   igrf_total_nt=F,igrf_north_nt=north,igrf_east_nt=east,igrf_down_nt=-up,
   igrf_declination_deg=float(np.degrees(np.arctan2(east,north))),igrf_inclination_deg=float(np.degrees(np.arctan2(-up,H))),
   corrected_native_mean_nt=float(values.mean()),corrected_native_sd_nt=float(values.std(ddof=1)),
   measured_minus_igrf_nt=float(values.mean()-F),igrf_change_for_100m_height_nt=F100-F,
   igrf_change_if_using_2026_12_03_nt=Fsameday-F,native_pairs=len(s)))

out=pd.DataFrame(rows);out.to_csv(O/'igrf44_47.csv',index=False)
result={'model':'IGRF14, degree 1–13; IAGA-VMOD ppigrf installed implementation',
 'coefficient_file':str(coefficient),'coefficient_sha256':hashlib.sha256(coefficient.read_bytes()).hexdigest(),
 'input_reference':'Geodetic WGS84 latitude/longitude and GPS_RAW_INT.alt_ellipsoid, mm converted to km; not lidar AGL.',
 'date_reference':'Flight controller SYSTEM_TIME UTC interpolated on Pi monotonic reception times. Pi wall clock disagrees; no Pi wall date used for IGRF.',
 'window_selection':'Flight44 longest high relaxed interval158–162s; Flight47 highest relaxed lower-motion interval174–176s. Same frozen38+static residual47 correction on native disjoint pairs.',
 'results':rows,'interpretation':'Measured-minus-IGRF includes local crustal/cultural field, temporal external field, and instrument/calibration error. It is not independently validated geological anomaly or sensor error.',
 'sources':['https://geomagnetism.bgs.ac.uk/data_service/models_compass/igrf_calc.html','https://github.com/IAGA-VMOD/ppigrf','https://doi.org/10.5281/zenodo.14012302']}
(O/'igrf44_47.json').write_text(json.dumps(result,indent=2))
assert out.igrf_total_nt.between(40000,45000).all()
assert (out.igrf_change_if_using_2026_12_03_nt.abs()<1).all()
print(out.round(4).to_string(index=False))
print('44 minus47: measured',float(out.corrected_native_mean_nt.iloc[0]-out.corrected_native_mean_nt.iloc[1]),
 'IGRF',float(out.igrf_total_nt.iloc[0]-out.igrf_total_nt.iloc[1]))
