"""Paired counterfactual: stationary field at every measurement, other errors retained."""
import argparse,json
from pathlib import Path
import numpy as np
import study as s

BASE=Path(__file__).resolve().parent
OUT=BASE/'stationary_measurement'

def check(data):
    # Compare complete input tuples: only the measured field may change.
    for rid,speed,ci in [(0,15.,0),(4,60.,6),(8,40.,8)]:
        old=s.readings(data,rid,0,speed,s.CASES[ci])
        new=s.readings(data,rid,0,speed,s.CASES[ci],instant=True)
        for i in [0,1,2,3,5,6]:assert np.array_equal(old[i],new[i])
        # Reconstruct exactly the changed field component, independently of reading noise.
        t,d,x,y=old[:4];ss,px,py=data['paths'][rid];record=s.CASES[ci][3]
        dq=d[:,None]+speed*.001*record*s.QX[None,:]
        xx=np.interp(dq,ss,px);yy=np.interp(dq,ss,py)
        point=s.lookup(data['z'],x,y)+np.interp(d,ss,data['unmap'][rid*2])+np.interp(d,ss,data['level'][rid*2])
        moving=(s.lookup(data['z'],xx.ravel(),yy.ravel()).reshape(dq.shape)+np.interp(dq,ss,data['unmap'][rid*2])+np.interp(dq,ss,data['level'][rid*2]))@s.QW
        assert np.allclose(new[4]-old[4],point-moving,atol=1e-10)
    print('Pairing checks passed: positions, times, aiding and noise unchanged',flush=True)

if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('stage',choices=['track','acquire','check']);args=p.parse_args()
    for folder in ['results','figures']:(OUT/folder).mkdir(parents=True,exist_ok=True)
    with np.load(BASE/'results/prepared.npz') as a:data={k:a[k] for k in a.files}
    check(data)
    (OUT/'ASSUMPTIONS.md').write_text('''# Stationary-measurement counterfactual

User request: remove error due to motion at the measurement point, retaining all other errors.

Every observation samples the field at its record-midpoint position, rather than averaging the field along the recording path. Sensor noise, fixed spatial map mismatch, levelling, residual daily variation, constant offset, time stamps, observation count, cadence, trajectories, dead-reckoning draws and filter seeds match the original experiment exactly. A point sample of the unresolved spatial field replaces its moving-window average as well; this is necessary for a stationary measurement.

The stops are an idealized zero-time operation. No dwell, braking, acceleration, power/endurance penalty, added wait-time daily drift or extra motion-aiding information from knowing the vehicle is stopped is modeled. Speeds therefore refer to the original between-reading progress schedule, not a physically realized stop-and-go mission. This is the user's no-motion-error counterfactual, not an optimized mission with real stops.

The earlier navigation model did not simulate FID failure/dropout, within-head dephasing or roll-induced errors. Consequently removing motion cannot quantify recovery from those missing effects. The counterfactual removes the recording-window spatial averaging and midpoint-prediction mismatch; a stationary instrument has no motion chirp by assumption. Sensor noise is retained: 'perfect measurement' here does not mean a noiseless sensor or perfect map.

The same 1,536-particle tracking estimator and 50 m acquisition grid are retained to isolate the forward-model change. Previous particle-count and confidence-calibration limits still apply. All reported results are simulations at nominal 80 m AGL on the real GSI reference map. Platform interference remains excluded.
''')
    s.ROOT=OUT
    if args.stage=='track':s.run_track(data,instant=True)
    if args.stage=='acquire':s.run_acquire(data,instant=True)
