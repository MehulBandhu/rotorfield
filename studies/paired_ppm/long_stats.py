from long_curvature import *
E=R.parents[2]/'docs/evidence'
init()
z=np.load(C/'curves.npz')
a=z['VIO_none'];b=z['VIO_T'];u=z['Plan_T']
v=a[:,-1]-b[:,-1]
j=np.argmin(abs(v-np.median(v)))
print('example',j,v[j],np.median(v),a[j,-1],b[j,-1],a[j].max(),b[j].max())
example=solve(divmod(j,5),True)
np.savez(C/'example.npz',**example)
for k in ['VIO_none','VIO_T','IMU_none','IMU_T','Plan_T']:
    assert np.isclose(np.linalg.norm(example[k][-1]-example['truth'][-1]),z[k][j,-1])
    print(k,np.round(np.percentile(z[k][:,[250,500,750,1000]],[50,95],axis=0),3),'over200',(z[k][:,-1]>200).sum())
groups=routes.cluster.values.repeat(5)
blocks=[np.where(groups==g)[0] for g in np.unique(groups)]
rand=np.random.default_rng(8224)
ix=[np.concatenate([blocks[h] for h in rand.integers(0,len(blocks),len(blocks))]) for _ in range(2000)]
def paired(x,y,title):
    stat=lambda p,q: (np.median(p)-np.median(q),np.median(p-q),np.mean(p>q))
    cen=np.array(stat(x,y))
    ci=np.percentile([stat(x[i],y[i]) for i in ix],[2.5,97.5],axis=0)
    print(title,np.round(np.vstack([cen,ci]),3),'wins',(x>y).sum(),'lost',(x<y).sum())
    return [title,*np.stack([cen,*ci],axis=1).ravel()]
res=[paired(a[:,-1],b[:,-1],'VIO minus VIO + PPM'),paired(a[:,-1],u[:,-1],'VIO minus plan + PPM'),paired(b[:,-1],b[:,500],'VIO + PPM at 20 km minus 10 km'),paired(a[:,-1],a[:,500],'VIO at 20 km minus 10 km'),paired(z['VIO_T_ref'][:,-1],b[:,-1],'Original white noise minus reduced white noise'),paired(z['VIO_10nT'][:,-1],b[:,-1],'10 nT minus best signal model')]
pd.DataFrame(res,columns=['comparison']+[k+s for k in ['difference_of_medians_m','median_difference_m','fraction_positive'] for s in ['','_low','_high']]).to_csv(E/'ppm-20km-paired.csv',index=False)
summary={'distance_m':dist}
cols={'route':np.arange(500)//5,'draw':np.arange(500)%5,'gradient_band':routes.band.values.repeat(5)}
for name in z.files:
    vals=z[name]
    for quant,val in zip([50,95],np.percentile(vals,[50,95],axis=0)):
        summary[name+'_P'+str(quant)+'_m']=val
    for i in (5,10,15,20):cols[name+'_'+str(i)+'km_m']=vals[:,50*i]
    print(name, np.percentile(vals[:,-1],[50,95]).round(3))
pd.DataFrame(cols).to_csv(E/'ppm-20km-flights.csv',index=False,float_format='%.5f')
pd.DataFrame(summary).to_csv(E/'ppm-20km-distance.csv',index=False,float_format='%.5f')
print('med vs raw at 1km steps',np.median(u,axis=0)[::50].round(1),np.median(a,axis=0)[::50].round(1))
print('P95 10/20km',np.percentile(b[:,[500,-1]],95,axis=0))
print('proportion over 200 by km',np.mean(b[:,::250]>200,axis=0))
print('nav model initial velocities and positions shared',np.max(abs(a[:,0]-b[:,0])))
assert np.array_equal(a[:,0],b[:,0])

