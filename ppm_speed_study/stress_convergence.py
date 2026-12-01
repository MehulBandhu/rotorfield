"""Fixed diagnostic subset; no threshold tuning and no p95 from small subsets."""
import numpy as np
import pandas as pd
import stress as q
from stress_kernel import filter_track

d=q.load_data();rows=[]
for trial in range(6):
    speed=60.
    for ci in [0,2]:
        case=q.CASES[ci];o=q.observations(d,trial,speed,ci);sch=o['sch']
        for scenario in ['nominal','drop30','set2','set2_drop30','combined']:
            z,valid,grade=q.scenario_input(o,scenario);drx,dry,_,_=o['dr'][grade]
            params=np.array([.00632455532,.00316227766,.00632455532,.00316227766,1800.,np.sqrt(.05**2+(speed*np.radians(.2))**2/2)]) if grade==0 else np.array([np.radians(2),np.radians(1),.02,0.,300.,np.sqrt(.3**2+(speed*np.radians(.2))**2/2)])
            for N in [1536,4096,8192] if trial==4 else [1536,4096]:
                a=filter_track(d['z'],d['fmap'],z,valid,sch['t'],sch['dist'],o['tx'],o['ty'],drx,dry,sch['Fs'],sch['Qs'],sch['P0'],case[4],params,8000+100*(trial%12)+10*(trial//12)+int(speed),N,np.array([len(sch['t'])-1]))[0]
                rows.append(dict(trial=trial,case=case[0],scenario=scenario,particles=N,error_m=a[2],r95_m=a[3],covered=a[4]))
    print('Convergence trial',trial,'complete',flush=True)
pd.DataFrame(rows).to_csv(q.ROOT/'results/particle_checks.csv',index=False)
print('Convergence diagnostic saved',flush=True)
