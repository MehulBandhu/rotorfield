"""Unretuned checks: filtering order and nearby downloaded ground-survey records."""
from pathlib import Path
import os
import hashlib,json,struct
import numpy as np
import pandas as pd
from scipy import signal
from pyproj import Geod

ROOT=Path(__file__).resolve().parent;O=ROOT/'confidence_audit';O.mkdir(exist_ok=True)
p=json.loads((ROOT/'results/calibration_package.json').read_text());c=p['baseline_38'];e=p['selected_residual_47']
info=json.loads((ROOT/'results/flight47_calibration_assessment.json').read_text());hash_before=hashlib.sha256((ROOT/'results/flight47_frozen_models.json').read_bytes()).hexdigest()
assert hash_before==info['frozen_model_sha256']
def corrected(v):
 vc=(v-np.array(c['offset_ut']))@np.array(c['matrix']).T
 u=vc/np.linalg.norm(vc,axis=1)[:,None];x,y,z=u.T
 X=np.column_stack([u,40*(x*x-z*z),40*(y*y-z*z),80*x*y,80*x*z,80*y*z])
 base=1000*np.linalg.norm(vc,axis=1)
 return base,base-(X-e['reference_feature_mean'])@np.array(e['coefficients'])
sos=signal.butter(6,8,fs=40,output='sos');rows=[];quiet=[]
for n in [44,45,46,47]:
 d=pd.read_csv(ROOT/f'results/flight_{n}_native.csv');z=d[d[['bx_ut','by_ut','bz_ut','discharge_a']].notna().all(axis=1)]
 assert z.t.diff().dropna().max()<.1
 native=z[['bx_ut','by_ut','bz_ut']].to_numpy();bn,fn=corrected(native)
 t40=np.arange(np.ceil(z.t.iloc[0]*40),np.floor(z.t.iloc[-1]*40))/40;t=t40[::2]
 vi=np.column_stack([np.interp(t40,z.t,z[k]) for k in ['bx_ut','by_ut','bz_ut']])
 vf=signal.sosfiltfilt(sos,vi,axis=0)[::2];bv,fv=corrected(vf)
 bs=signal.sosfiltfilt(sos,np.interp(t40,z.t,bn))[::2]
 fs=signal.sosfiltfilt(sos,np.interp(t40,z.t,fn))[::2]
 bands={'all_powered':(np.interp(t,z.t,z.armed)>.99)&(np.interp(t,z.t,z.discharge_a)>12)}
 if n==47:
  train=np.zeros(len(t),bool)
  for lo,hi in info['fit_runs_s']:train|=(t>=lo-1e-8)&(t<hi-1e-8)
  bands['source47_fit_samples']=train
 for phase,mask in bands.items():
  for model,vector,scalar in [('ellipsoid38',bv,bs),('residual47',fv,fs)]:
   delta=vector[mask]-scalar[mask]
   rows.append(dict(flight=n,phase=phase,model=model,n=int(mask.sum()),
    mean_vector_minus_scalar_nt=float(delta.mean()),rms_difference_nt=float(np.sqrt(np.mean(delta**2))),
    min_difference_nt=float(delta.min()),max_difference_nt=float(delta.max()),
    abs_p95_difference_nt=float(np.percentile(abs(delta),95))))
 if n!=46:
  old=pd.read_csv(ROOT/f'results/flight_{n}_candidate_series.csv')
  np.testing.assert_allclose(fv,old.residual_TL_static47,atol=1e-7)
 windows=pd.read_csv(ROOT/f'results/flight_{n}_quiet_selection.csv')
 for r in windows.itertuples():
  if r.height_m<.5:continue
  mask=(t>=r.start_s)&(t<r.end_s)
  if mask.sum()<10:continue
  quiet.append(dict(flight=n,start_s=r.start_s,end_s=r.end_s,height_m=r.height_m,
   original_strict=bool(r.accepted),filtered_vector_mean_nt=float(fv[mask].mean()),
   filtered_scalar_mean_nt=float(fs[mask].mean()),difference_nt=float((fv[mask]-fs[mask]).mean())))
 pd.DataFrame(dict(t=t,vector_first_nt=fv,scalar_first_nt=fs,difference_nt=fv-fs)).to_csv(O/f'flight_{n}_filter_order.csv',index=False)
pd.DataFrame(rows).to_csv(O/'filter_order_summary.csv',index=False);pd.DataFrame(quiet).to_csv(O/'filter_order_windows.csv',index=False)

def read_point_dbf(path):
 # Exact-format reader for these numeric/string DBFs; checked against companion Point SHP.
 data=path.read_bytes();n=struct.unpack_from('<I',data,4)[0];h,length=struct.unpack_from('<HH',data,8)
 assert data[h-1]==13 and len(data)>=h+n*length
 fields=[]
 for off in range(32,h-1,32):
  f=data[off:off+32];fields.append((f[:11].split(b'\0')[0].decode('ascii'),chr(f[11]),f[16]))
 assert 1+sum(f[2] for f in fields)==length
 shapes=path.with_suffix('.shp').read_bytes();assert struct.unpack_from('<i',shapes,32)[0]==1
 coords=[];offset=100
 while offset<len(shapes):
  recnum,words=struct.unpack_from('>ii',shapes,offset);offset+=8;body=shapes[offset:offset+words*2];offset+=words*2
  assert len(body)==20 and struct.unpack_from('<i',body)[0]==1
  coords.append(struct.unpack_from('<dd',body,4))
 assert len(coords)==n
 out=[]
 for i in range(n):
  row=data[h+i*length:h+(i+1)*length]
  assert row[:1]==b' ', 'Unexpected deletion flag; require a general DBF reader.'
  off=1;r={'source':path.stem,'source_dbf_sha256':hashlib.sha256(data).hexdigest()}
  for key,kind,size in fields:
   value=row[off:off+size].decode('utf-8').strip();off+=size
   assert kind in ['N','C']
   r[key]=float(value) if kind=='N' and value else value
  # Attribute coordinates are rounded to five decimals; SHP Point coordinates retain more digits.
  np.testing.assert_allclose(coords[i],[r['longitude_'],r['latitude_r']],atol=1e-5,rtol=0)
  r['geometry_lon'],r['geometry_lat']=coords[i]
  out.append(r)
 return out

# NGDR_SURVEY_DIR points to the extracted ground survey with paired DBF and SHP files.
survey_dir=Path(os.environ.get('NGDR_SURVEY_DIR', ROOT.parent/'input'/'ngdr')).expanduser()
files=sorted(survey_dir.rglob('*.dbf'))
if not files: raise FileNotFoundError('Set NGDR_SURVEY_DIR to the extracted ground survey directory.')
survey=pd.DataFrame([row for file in files for row in read_point_dbf(file)])
np.testing.assert_allclose(survey.observed_m-survey.igrf_nt,survey.magnetic_a,atol=2e-6)
geod=Geod(ellps='WGS84');sites=pd.read_csv(ROOT/'reference_check/sites.csv');near=[]
for r in sites.itertuples():
 _,_,distance=geod.inv(np.full(len(survey),r.longitude),np.full(len(survey),r.latitude),survey.geometry_lon.to_numpy(),survey.geometry_lat.to_numpy())
 a=survey.copy();a['distance_m']=distance;a=a.nsmallest(5,'distance_m');a['flight']=r.flight;near.append(a)
near=pd.concat(near,ignore_index=True);near.to_csv(O/'nearest_downloaded_survey_points.csv',index=False)
# Window-specific distances: compare each observation's F-IGRF, never raw totals from different reference epochs.
comparison=[]
for r in pd.read_csv(ROOT/'reference_check/igrf44_47.csv').itertuples():
 _,_,distance=geod.inv(np.full(len(survey),r.longitude),np.full(len(survey),r.latitude),survey.geometry_lon.to_numpy(),survey.geometry_lat.to_numpy())
 ix=int(np.argmin(distance));a=survey.iloc[ix]
 comparison.append(dict(flight=r.flight,start_s=r.start_s,end_s=r.end_s,drone_latitude=r.latitude,drone_longitude=r.longitude,
  drone_mean_nt=r.corrected_native_mean_nt,drone_igrf14_nt=r.igrf_total_nt,drone_F_minus_igrf_nt=r.measured_minus_igrf_nt,
  nearest_survey_gid=int(a.gid),survey_source=a.source,survey_latitude=a.geometry_lat,survey_longitude=a.geometry_lon,distance_m=float(distance[ix]),
  survey_observed_total_nt=a.observed_m,survey_attached_igrf_nt=a.igrf_nt,survey_anomaly_nt=a.magnetic_a,
  raw_total_difference_nt=r.corrected_native_mean_nt-a.observed_m,
  reference_adjusted_difference_nt=r.measured_minus_igrf_nt-a.magnetic_a))
comparison=pd.DataFrame(comparison);comparison.to_csv(O/'survey_comparison_44_47.csv',index=False)
(O/'assessment.json').write_text(json.dumps({'frozen_model_sha256':hash_before,
 'no_model_or_data_edits':'Original logs, calibration parameters and old results unchanged; diagnostics only.',
 'filtering':'Vector-before-norm filtering and scalar-after-norm filtering compared with identical8Hz filters. Differences during rotation are processing-order sensitivity, not independently known sensor error. Latest native scalar plots and scalar averages do not use the vector filter.',
 'survey_files':[str(f) for f in files],'survey_internal_check':'SHP Point geometry agrees with longitude/latitude fields; observed_m minus igrf_nt equals magnetic_a within2e-6nT.',
 'survey_metadata_limit':'DBF contains no survey date, station elevation, instrument uncertainty, base-station treatment or exact IGRF version. Attached IGRF field differs from2026 model; raw total comparison is not like-for-like.',
 'interpretation':'Nearby reference-adjusted agreement is regional consistency only: stations are hundreds of metres away, surface heights/dates differ, and main-field version/temporal corrections remain uncertain. No absolute calibration validation and no new fit or offset adjustment.'},indent=2))
assert hash_before==hashlib.sha256((ROOT/'results/flight47_frozen_models.json').read_bytes()).hexdigest()
print('FILTER ORDER');print(pd.DataFrame(rows).round(2).to_string(index=False));print('SURVEY COMPARISON');print(comparison.round(3).to_string(index=False))
