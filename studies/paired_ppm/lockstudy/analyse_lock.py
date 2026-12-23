from pathlib import Path
import numpy as np,pandas as pd
D=Path(__file__).resolve().parent
E=D.parents[2]/'docs/evidence'
L=D.parent/'results/long/curvature/lock'
d=pd.read_csv(L/'trials.csv')
b=d.query('scenario=="base"')
x=b.pivot(index=['route','draw'],columns='method',values='end_m')
g=b.query('method=="Plan_IMU_PPM"').cluster.to_numpy()
rng=np.random.default_rng(64762)
indices=[np.where(g==k)[0] for k in np.unique(g)]
samples=[np.concatenate([indices[j] for j in rng.integers(0,len(indices),len(indices))]) for i in range(2000)]
o=[]
for alt,ref in [('Plan_IMU_PPM','Plan_PPM'),('Plan_IMU_PPM','Plan_IMU'),('Plan_IMU_PPM','Plan_VIO'),('Plan_IMU_PPM','VIO'),('Plan_VIO_PPM','Plan_VIO')]:
    a,c=x[alt].values,x[ref].values
    f=lambda p,q: [np.median(q)-np.median(p),np.percentile(q,95)-np.percentile(p,95),np.mean(p<q)]
    ci=np.percentile([f(a[j],c[j]) for j in samples],[2.5,97.5],axis=0)
    print(alt,ref,int((a<c).sum()),np.round(np.vstack([f(a,c),ci]),2).tolist())
    o.append([alt,ref,int((a<c).sum()),*np.stack([f(a,c),*ci],axis=1).ravel()])
pd.DataFrame(o,columns=['target','reference','wins']+[k+s for k in ['median_gain_m','p95_gain_m','win_share'] for s in ['','_lo','_hi']]).to_csv(E/'lock-paired.csv',index=False,float_format='%.5f')
# Describe how a wrong fix develops. Pick a recovered event closest to the median peak of that group.
a=b[b.method=='Plan_IMU_PPM'].reset_index(drop=True)
p=a[a.recovered==1]
j=(p.peak_m-p.peak_m.median()).abs().idxmin()
print('example',j,a.iloc[j].to_dict())
z=np.load(L/f'{j:03}.npz')
s,e,r,u=z['Plan_IMU_PPM'].T
pd.DataFrame({'seconds':np.arange(len(s)),'distance_m':s,'error_m':e,'nominal_radius_m':r,'updates':u.astype(int)}).to_csv(E/'lock-example.csv',index=False,float_format='%.5f')
# Additional diagnostic only. Does the reported uncertainty distinguish reliable estimates?
out=[]
for m in ['Plan_PPM','Plan_IMU_PPM','Plan_VIO_PPM']:
    rows=[]
    for i in range(405):
        s,e,r,u=np.load(L/f'{i:03}.npz')[m].T
        ix=np.arange(60,len(s))
        rows.append((s[ix],e[ix],r[ix],u[ix]-u[ix-10]))
    s,e,r,u=[np.concatenate(y) for y in zip(*rows)]
    for lo,hi in [(0,50),(50,100),(100,150),(150,200),(200,np.inf)]:
        select=(r>=lo)&(r<hi)&(u>=5)
        if not select.any():continue
        out.append([m,lo,hi,select.sum(),np.mean(e[select]>200),np.mean(e[select]<=r[select]),np.median(e[select])])
    print(m,'false samples',np.mean((r<=200)&(e>200)&(u>=5)), 'inside',np.mean(e<=r))
pd.DataFrame(out,columns='method radius_min radius_max epochs over_200_share inside_radius_share median_error_m'.split()).to_csv(E/'lock-reliability.csv',index=False,float_format='%.5f')
print(a.groupby('turn').agg(dict(false_lock='sum',start_s='size',peak_m='median')))
print('end within 200',sum((a.false_lock==1)&(a.end_m<=200)),'under100',sum((a.false_lock==1)&(a.end_m<=100)))

