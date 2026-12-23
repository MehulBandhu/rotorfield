"""Exploratory post-hoc association with field ambiguity on the nominal plan."""
from investigate import more_routes, E, Z, unit, look, np, pd
def difference(row):
    # Same nominal midpoint placement and heading function as long_run.world.
    ds=3.
    s=(np.arange(6667)+.5)*ds
    theta=row.angle+row.turn*(.64*np.sin(s*2*np.pi/6100)+.21*np.sin(s*2*np.pi/2800))
    path=ds*np.cumsum(unit(theta),axis=0)
    path+=np.array([row.x,row.y])-path[round(10000/ds)-1]
    # 50 points per km. Remove a constant scalar offset in each comparison.
    pts=path[np.rint((np.arange(10.,20000.,20.)/ds)).astype(int)-1]
    baseline=look(Z,pts)
    diffs=[]
    for ang in np.arange(16)*np.pi/8:
        delta=look(Z,pts+200*np.array([np.cos(ang),np.sin(ang)]))-baseline
        diffs.append(delta.reshape(20,50).std(axis=1))
    return np.median(np.min(diffs,axis=0))
if __name__=='__main__':
    a=more_routes().iloc[100:].copy()
    a['contrast_nt']=a.apply(difference,axis=1)
    assert np.isfinite(a.contrast_nt).all()
    a['third']=pd.qcut(a.contrast_nt,3,labels=['low','middle','high'])
    d=pd.read_csv(E/'lock-flights.csv').query("method=='Plan_IMU_PPM' and scenario=='base'")
    r=a[['third','contrast_nt','turn']].join(d.groupby('route').agg(flags=('false_lock','sum'),runs=('end_m','size'),over500=('end_over500','sum')))
    r.to_csv(E/'lock-route-contrast.csv',index_label='route',float_format='%.5f')
    print(r.groupby('third',observed=True).agg(dict(flags='sum',runs='sum',contrast_nt=['min','max'],over500='sum')))
    print(r.groupby(['third','turn'],observed=True).agg(dict(flags='sum',runs='sum')))

