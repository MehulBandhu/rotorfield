"""Decimation test. Keep sensor noise, route and recording window fixed within each flight."""
from run import *
from scipy.signal import lfilter
Q=R/'rate'
speeds=[5,10,15,20,25]
def job(task):
    i,k,v=task
    w=world(i,k,v);n=len(w['t']); obs=readings(w)
    raw=obs['5Hz-25']
    rr=np.random.default_rng([418922,i,k,v,1])
    rr.normal(0,3,2);rr.normal(0,prof['sigma_initial_velocity_per_axis_m_s'],2)
    slope=9.80665*prof['sigma_effective_tilt_rate_per_axis_rad_s']*ou(rr,n,42.,2)
    term=lfilter([1],[1,-np.exp(-dt/110)],np.vstack([np.zeros((1,2)),dt*slope[:-1]]),axis=0)
    m=w['motion'][1]; modified=m[1].copy();modified[:,:2]-=term
    out=[]
    for step in (0,23,5,1,-23,-5):
        if step<0:q=obs['Lite' if step==-23 else '1Hz-10']
        else:
            q=raw.copy()
            if step:q[np.arange(n)%step!=0]=np.nan
            else:q[:]=np.nan
        for mode,label in enumerate(['Plan','INS','VIO','INS-no-tilt']):
            m,kind=((w['motion'][mode],mode) if mode<3 else ((w['motion'][1][0],modified),1))
            a=filt(m,q,kind,v)
            err=np.linalg.norm(a[:,:2]-w['truth'],axis=1)
            out.append([i,k,v,label,step,err[300],err[-1],np.median(err[300:np.searchsorted(w['s'],9000.)]),np.isfinite(q[:,0]).sum()])
    return out
if __name__=='__main__':
    Q.mkdir(exist_ok=True)
    assert json.loads((R/'frozen.json').read_text())==freeze()
    rows=[]
    with ProcessPoolExecutor(4) as pool:
        for n,rs in enumerate(pool.map(job,[(i,k,v) for v in speeds for i in range(20,120) for k in range(5)],chunksize=4)):
            rows.extend(rs)
            if (n+1)%250==0:print(n+1,flush=True)
    t=pd.DataFrame(rows,columns='route draw speed method step first60 end enroute valid'.split())
    assert len(t)==60000 and not t.isna().any().any()
    t.to_csv(Q/'trials.csv',index=False)
    trial=pd.read_csv(R/'test.csv')
    for v in (5,15,25):
        for m in ('VIO','Plan','INS'):
            for step,name in [(0,'none'),(1,'5Hz-25'),(-23,'Lite'),(-5,'1Hz-10')]:
                ref=trial[(trial['case']=='base')&(trial.method==m)&(trial.speed==v)&(trial.sensor==name)]
                curr=t[(t.method==m)&(t.speed==v)&(t.step==step)]
                assert np.allclose(ref.end,curr.end) and np.allclose(ref.t60,curr.first60)
    t['error_m']=np.where(t.method.str.startswith('INS'),t.first60,t.end)
    a=t.groupby(['method','speed','step']).agg(n=('error_m','size'),median_m=('error_m','median'),p95_m=('error_m',lambda a:a.quantile(.95)),valid=('valid','median')).reset_index()
    a['period_s']=a.step.abs()*.2
    a.to_csv(Q/'speed.csv',index=False)
    print(a.pivot(index=['method','speed'],columns='step',values='median_m').round(1))
    g=routes.cluster.to_numpy()[20:].repeat(5)
    groups=[np.flatnonzero(g==j) for j in np.unique(g)]
    rng=np.random.default_rng(79213)
    ids=[np.concatenate([groups[j] for j in rng.integers(len(groups),size=len(groups))]) for _ in range(2000)]
    pairs=[]
    for m in ('Plan','INS','VIO','INS-no-tilt'):
        for v in speeds:
            p=t[(t.method==m)&(t.speed==v)].pivot(index=['route','draw'],columns='step',values='error_m')
            for f,s in [(23,1),(5,1),(23,5),(-23,1),(-5,1)]:
                diff=(p[f]-p[s]).values
                ci=np.percentile([np.median(diff[ii]) for ii in ids],[2.5,97.5])
                pairs.append([m,v,f,s,np.median(diff),*ci,np.mean(diff<0)])
    pd.DataFrame(pairs,columns='method speed slow fast median_gain_m low high worse'.split()).to_csv(Q/'paired.csv',index=False)
    print('complete')

