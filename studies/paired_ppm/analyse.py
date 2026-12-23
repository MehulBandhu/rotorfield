"""Paired inference by geographic block. Require all trials, no trimming."""
from run import *
def bands(a):
    return np.percentile(a,[2.5,97.5])
def main():
    assert json.loads((R/'frozen.json').read_text())==freeze()
    d=pd.read_csv(R/'test.csv')
    assert len(d)==51500 and not d.duplicated(COLS[:6]).any()
    assert np.isfinite(d.select_dtypes(include='number')).all().all() and (d.used<=d.received).all()
    d['band']=routes.band.values[d.route]
    test=routes[routes.test==1]
    assert len(test)==100 and test.turn.sum()==50
    assert (d.groupby(COLS[2:6]).size()==500).all()
    s=d[(d.speed==15)&(d.case=='base')]
    keys=['speed','case','method','sensor']
    def summarise(frame,keys):
        return frame.groupby(keys).agg(n=('end','size'),median_m=('end','median'),p95_m=('end',lambda e:e.quantile(.95)),
                median_60s_m=('t60','median'),p95_60s_m=('t60',lambda e:e.quantile(.95)),
                median_enroute_m=('enroute','median'),above_200m=('end_over200','mean'),
                outside95=('outside95','mean'),median_end_of_gap_m=('outage_end','median'),median_used=('used','median'))
    table=summarise(d,keys);table.to_csv(R/'summary.csv')
    summarise(s,['band','method','sensor']).to_csv(R/'by_gradient.csv')
    print(table.loc[(15,'base')].round(2).to_string())
    cl=np.repeat(test.cluster.values,5)
    groups=[np.where(cl==j)[0] for j in np.unique(cl)]
    print('clusters',len(groups))
    rng=np.random.default_rng(20261222)
    ids=[np.concatenate([groups[j] for j in rng.integers(len(groups),size=len(groups))]) for _ in range(2000)]
    def extract(df,method,sensor,outcome):
        v=df[(df.method==method)&(df.sensor==sensor)].sort_values(['route','draw'])
        assert len(v)==500 and (v.route.to_numpy()==np.repeat(test.id.values,5)).all()
        return v[outcome].to_numpy()
    def compare(v,w):
        delta=v-w
        bs=np.array([(np.median(v[i])-np.median(w[i]),np.median(delta[i])) for i in ids])
        return [np.median(v),np.median(w),np.median(v)-np.median(w),*bands(bs[:,0]),np.median(delta),*bands(bs[:,1]),(w>v).mean()]
    pairs=[]
    for method in MODES:
        metric='t60' if method=='INS' else 'end'
        def comp(l,r,m=metric):
            v=extract(s,method,l,m);w=extract(s,method,r,m)
            pairs.append([method,m,l,r,*compare(v,w)])
        for sensor in REF+['binned','waveform','shuffle']:comp('none',sensor)
        for noise in [5,10,25,50]:
            comp('1Hz-10','5Hz-'+str(noise))
        comp('Lite','5Hz-25');comp('binned','5Hz-25')
        comp('none','5Hz-25','enroute')
    df=pd.DataFrame(pairs,columns='method metric baseline sensor before after median_difference diff_low diff_high median_gain gain_low gain_high worse'.split())
    df.to_csv(R/'paired.csv',index=False);print(df[df.sensor=='5Hz-25'].round(3).to_string(index=False))
    gain=extract(s,'VIO','none','end')-extract(s,'VIO','5Hz-25','end')
    index=np.argmin(abs(gain-np.median(gain)))
    rid=20+index//5;draw=index%5
    print('example',rid,draw,gain[index])
    w=world(rid,draw,15);q=readings(w)['5Hz-25']
    data={k:w[k] for k in ['t','truth','s','z']}; data['readings']=q
    curves=np.load(R/'test.npz')
    assert np.allclose(curves['VIOnone'][:,500]-curves['VIO5Hz-25'][:,500],gain,atol=.0001)
    for i,name in enumerate(MODES):
        for sensor,measurement in [('none',None),('5Hz-25',q)]:
            a=filt(w['motion'][i],measurement,i,15);data[name+sensor]=a[:,:2]
            assert abs(np.linalg.norm(a[-1,:2]-w['truth'][-1])-extract(s,name,sensor,'end')[index])<1.e-6
    np.savez(R/'example.npz',route=rid,draw=draw,**data)
    horizons=[1,2,5,10,20,30,60]
    rows=[]
    for i in test.id:
        for k in range(5):
            w=world(i,k,15);m=w['motion'][1]
            a=filt(m,None,1,15);e=a[:,:2]-w['truth']
            rows.append(np.linalg.norm(e[np.array(horizons)*5]-e[0],axis=1))
            if k==0:
                sens=readings(w)['5Hz-25']
                for j in [0,1,2]:
                    m=w['motion'][j]
                    full=filt(m,sens,j,15);prefix=filt((m[0],m[1][:401]),sens[:401],j,15)
                    assert np.array_equal(prefix,full[:401])
    motion=np.sqrt(np.mean(np.square(rows),axis=0))
    ref=np.array([a['observed_rms_discrepancy_m'] for a in prof['comparison'] if a['split']=='holdout'])
    print('drift',motion,'ref',ref)
    pd.DataFrame(dict(seconds=horizons,rms_sim_m=motion,recorded_reference_m=ref)).to_csv(R/'coast.csv',index=False)
    print('all checks passed')
if __name__=='__main__':main()
