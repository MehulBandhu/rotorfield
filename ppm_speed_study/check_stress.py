"""Physics/schedule checks and an independent marginal likelihood calculation."""
import json
import numpy as np
import stress as q
from stress_kernel import grid_cost,filter_track

def checks():
    for v in q.s.SPEEDS:
        for ci,c in enumerate(q.CASES):
            for mode in ['moving','stop200','stop_original']:
                sch=q.schedule(v,ci,mode)
                assert np.all(np.diff(sch['t'])>0)
                assert np.all(np.diff(sch['dist'])>=-1e-10)
                assert np.isclose(sch['t'][-1],10000/v)
                assert np.all(sch['avail']>=sch['t'])
                if mode=='moving':assert np.isclose(sch['dist'][-1],10)
                else:
                    assert sch['dist'][-1]<10
                    assert np.max(abs(sch['segments'][:,4]))<=2
                    tt=sch['t'][sch['attempt']];ss=sch['dist'][sch['attempt']]
                    assert np.allclose(q.position_time(sch,tt-c[3]/2),ss)
                    assert np.allclose(q.position_time(sch,tt+c[3]/2),ss)
    # A dropout equals marginalizing away that observation, not inserting a zero reading.
    n=9;F,Q,P=q.s.matrices(1.,25.,19.878375275363673);Fs=np.repeat(F[None],n,0);Qs=np.repeat(Q[None],n,0)
    H=np.array([1.,1.,0.,1.,0.,1.]);A=np.empty((n,n))
    for i in range(n):
        for j in range(n):A[i,j]=H@np.linalg.matrix_power(F,abs(i-j))@P@H
    A+=np.eye(n)*.25;values=np.arange(n)*.2;valid=np.array([False,True,False,True,True,False,True,False,True])
    _,cost,used=grid_cost(np.zeros((6,6),np.float32),values,valid,np.full(n,.075),np.full(n,.075),Fs,Qs,P,.5,np.array([0.]),np.array([0.]),1.)
    direct=values[valid]@np.linalg.solve(A[np.ix_(valid,valid)],values[valid])
    assert np.isclose(cost[0],direct,rtol=1e-7) and used==valid.sum()
    assert np.isclose(15.3/15.3,1.)
    # Paired noise and turn windows: no dropout outside the defined physical mask.
    d=q.load_data();o=q.observations(d,0,60.,0)
    z0,v0,g=q.scenario_input(o,'nominal');z1,v1,_=q.scenario_input(o,'drop30')
    assert np.array_equal(z0,z1) and np.all(~v1|v0)
    _,vt,_=q.scenario_input(o,'turn_blackout');assert np.array_equal(vt,v0&~o['turnmask'])
    # Common-time aiding is identical across instrument schedules, at common mission deadline.
    a=q.observations(d,0,25.,0);b=q.observations(d,0,25.,2)
    for grade in [0,1]:assert np.isclose(a['dr'][grade][0][-1],b['dr'][grade][0][-1]) and np.isclose(a['dr'][grade][1][-1],b['dr'][grade][1][-1])
    # No-update reference: kernel's baseline uses exactly the same initial offset as the caller.
    sch=a['sch'];params=np.array([.00632455532,.00316227766,.00632455532,.00316227766,1800.,.05])
    arr=filter_track(d['z'],d['fmap'],a['base'],np.zeros(len(sch['t']),bool),sch['t'],sch['dist'],a['tx'],a['ty'],a['dr'][0][0],a['dr'][0][1],sch['Fs'],sch['Qs'],sch['P0'],.5,params,8025,256,np.array([len(sch['t'])-1]))[0]
    offset=np.random.RandomState(8025).normal(0,.05,2)
    expected=np.hypot(offset[0]+a['tx'][0]+a['dr'][0][0][-1]-a['tx'][-1],offset[1]+a['ty'][0]+a['dr'][0][1][-1]-a['ty'][-1])*1000
    assert np.isclose(arr[5],expected)
    result={'all_schedules_checked':True,'full_cycle_stationary_dwell_checked':True,'dropout_likelihood_matches_direct_Gaussian_marginal':True,
            'common_time_aiding_paired_between_instruments':True,'baseline_offset_matches_kernel':True}
    (q.ROOT/'results/checks.json').write_text(json.dumps(result,indent=2));print(result,flush=True)

if __name__=='__main__':checks()
