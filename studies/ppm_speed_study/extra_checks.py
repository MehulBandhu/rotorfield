"""Export source provenance, route/tuning/rotation checks and particle sensitivity."""
import sys,json,hashlib,platform
import study as s
with s.np.load(s.ROOT/'results/prepared.npz') as ar:data={k:ar[k] for k in ar.files}
rows=[]
for rid in range(6):
    case=s.CASES[6];speed=15.
    t,d,x,y,z,vm,pm=s.readings(data,rid,0,speed,case)
    F,Q,P=s.matrices(case[1],speed,19.878375275363673)
    for N in [8192,16384] if rid==4 else [8192]:
        a=s.track(data['z'],data['fmap'],z,vm,pm,x,y,case[1],F,Q,P,case[4],8000+rid*100+int(speed),N)
        rows.append(dict(route=rid,particles=N,error_m=a[-1,0]*1000,r95_m=a[-1,1]*1000,covered=a[-1,2]))
s.pd.DataFrame(rows).to_csv(s.ROOT/'results/particle_convergence.csv',index=False)
tuning=[];routes=[];rotation=[]
for rid in range(12):
    ds,x,y=data['paths'][rid];b=s.lookup(data['z'],x,y)+data['unmap'][rid*2]+data['level'][rid*2]
    tuning.append(dict(route=rid,band=int(data['bands'][rid]),span_nT=s.np.ptp(b),max_from_start_nT=s.np.max(s.np.abs(b-b[0])),
        lite_outside_fraction=s.np.mean(s.np.abs(b-b[0])>850),toroid_outside_fraction=s.np.mean(s.np.abs(b-b[0])>4500)))
    psi=s.np.unwrap(s.np.arctan2(s.np.gradient(x),s.np.gradient(y)))
    for speed in s.SPEEDS:
        t=ds/(speed*.001);rate=s.np.degrees(s.np.gradient(psi,t))
        rotation.append(dict(route=rid,speed=speed,yaw_rotation_rms_nT=.065*s.np.sqrt(s.np.mean(rate**2)),yaw_rotation_max_nT=.065*s.np.max(abs(rate))))
    for j in range(0,len(ds),25):
        routes.append(dict(route=rid,band=int(data['bands'][rid]),distance_km=ds[j],easting_m=x[j]*1000+607200,northing_m=y[j]*1000+1520325))
for name,values in [('tuning',tuning),('routes',routes),('rotation',rotation)]:
    s.pd.DataFrame(values).to_csv(s.ROOT/'results'/f'{name}.csv',index=False)
files=[s.SOURCE,s.OLD/'src/fl/gsi_sim.py',s.OLD/'src/fl/filt.py',s.OLD/'src/fl/aircraft.py',s.OLD/'gsi_results/stratified/subres_level.json']
hashes={}
for f in files:
    with open(f,'rb') as fp:hashes[str(f)]=hashlib.file_digest(fp,'sha256').hexdigest()
(s.ROOT/'results/provenance.json').write_text(json.dumps({'python':sys.version,'platform':platform.platform(),'numpy':s.np.__version__,'source_sha256':hashes},indent=2))
print('Extra checks and source provenance saved')
