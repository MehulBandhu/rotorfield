from figure import Canvas,OUT,R,B,O,M,K,L,W,Image,np,pd,Path
E=OUT.parent/'evidence'
Q=R/'rate'
def save(a,n):
    a.im.save(OUT/(n+'.png'))
    a.im.resize((820,round(820*a.im.height/a.im.width)),Image.Resampling.LANCZOS).save(Q/(n+'.png'))
def key(a,x,y,c,t,s):
    a.line([(x,y),(x+62,y)],c,3)
    if t==2:a.dot(x+31,y,7,W,c,3)
    else:a.mark(x+31,y,c,t,8)
    a.txt(x+80,y,s,27,c,bold=True)
def axes(a,left,right,top,bot,xt,yt,xlab,ylab):
    X=lambda x:left+(right-left)*(x-xt[0])/(xt[-1]-xt[0])
    Y=lambda y:bot-(bot-top)*(y-yt[0])/(yt[-1]-yt[0])
    a.txt(left,top-45,ylab,28,K,bold=True)
    for q in yt:
        a.line([(left,Y(q)),(right,Y(q))],L if q!=yt[0] else M,1.5)
        a.txt(left-17,Y(q),f'{q:,}',23,M,'rm')
    for q in xt:a.txt(X(q),bot+32,q,24,M,'mm')
    a.txt((left+right)/2,bot+86,xlab,26,K,'mm')
    return X,Y
def rates():
    d=pd.read_csv(Q/'speed.csv').query('step>0 and method in ("Plan","VIO","INS","INS-no-tilt")').copy()
    d['horizon']=np.where(d.method.str.startswith('INS'),'60 s','10 km')
    d['period_s']=d.period_s.round(1)
    d.drop(columns=['valid','step']).to_csv(E/'ppm-speed.csv',index=False)
    a=Canvas(1560,630,2)
    keys=[(23,'4.6 s',M,2),(5,'1 Hz',O,0),(1,'5 Hz',B,1)]
    for j,(_,s,c,t) in enumerate(keys):key(a,100+240*j,52,c,t,s)
    a.txt(1485,52,'σ = 25 nT     ·     n = 500',26,M,'rm')
    for j,(m,title,ys) in enumerate([('Plan','Plan + magnetics   ·   median error (m)',[60,75,90,105,120]),('VIO','VIO + magnetics   ·   median error (m)',[30,40,50,60,70])]):
        X,Y=axes(a,100+780*j,700+780*j,167,508,[5,10,15,20,25],ys,'Speed (m/s)',title)
        for step,label,c,t in keys:
            series=d[(d.method==m)&(d.step==step)].sort_values('speed')
            pts=[(X(row.speed),Y(row.median_m)) for row in series.itertuples()]
            a.line(pts,c,3.6)
            for x,y in pts:
                if t==2:a.dot(x,y,7.5,W,c,3)
                else:a.mark(x,y,c,t,8.5)
    save(a,'ppm-speed')
    d=pd.read_csv(Q/'trials.csv').query('speed==15 and step in (0,1) and method in ("VIO","INS")')
    f=d.pivot(index=['route','draw'],columns=['method','step'],values='first60')
    assert f.shape==(500,4)
    f.columns=['imu_m','imu_mag_m','vio_m','vio_mag_m']
    f.to_csv(E/'ppm-60s.csv')
def drone():
    d=pd.read_csv(E/'flight44-47-sites.csv').set_index('flight').loc[[44,45,47,46]]
    g=pd.read_csv(E/'flight44-47-high-altitude-samples.csv').groupby('flight').native_corrected_total_nt.agg(['mean','std']).loc[d.index]
    assert np.allclose(g['mean'],d.tl_mean_nt) and np.allclose(g['std'],d.tl_sd_nt)
    a=Canvas(1560,625,2)
    X,Y=axes(a,118,518,92,492,[0,400,800,1200],[0,400,800,1200],'East (m)','North (m)')
    a.txt(724,47,'Total field (nT)',28,K,bold=True)
    a.txt(1476,47,'Height (m)',27,K,'mm',True)
    F=lambda z:724+(z-41800)*1.78
    for z in range(41800,42101,100):
        x=F(z); a.line([(x,84),(x,492)],L,1.4);a.txt(x,524,f'{z:,}',24,M,'mm')
    a.line([(724,492),(F(42150),492)],M,1.5)
    for j,(_,r) in enumerate(d.iterrows()):
        c=B if r.qualifies else O
        name='ABCD'[j];y=126+j*106
        u=X((r.longitude-d.longitude.min())*108440+150)
        v=Y((r.latitude-d.latitude.min())*110635+60)
        a.dot(u,v,8,c if r.qualifies else W,c,3);a.txt(u+21,v+(-3 if j==1 else 5),name,26,c,bold=True)
        a.txt(651,y,name,29,c,'mm',True)
        a.txt(1476,y,f'{r.height_m:.1f}',27,K,'mm')
        x=F(r.tl_mean_nt);w=1.78*r.tl_sd_nt
        a.line([(x-w,y),(x+w,y)],c,3)
        for b in (x-w,x+w):a.line([(b,y-10),(b,y+10)],c,3)
        a.dot(x,y,9,c if r.qualifies else W,c,3)
        a.txt(x-73 if j!=2 else x+73,y,f'{r.tl_mean_nt:,.1f}',26,K,'rm' if j!=2 else 'lm')
    a.txt(1034,578,'Mean ± 1 SD',26,K,'mm')
    save(a,'drone-four-sites')
def line():
    source=E/'ppm-row-walk.csv'
    if not source.exists():
        walk=pd.read_csv(Path.home()/'Downloads/PPM0009.CSV').iloc[59:69]
        assert walk.field_nT.iloc[0]==41923.492 and walk.field_nT.iloc[-1]==41869.730
        grid=pd.read_csv(E/'ppm-ground-grid.csv').query('row==2').sort_values('station',ascending=False)
        pd.DataFrame(dict(station=grid.station.values,grid_nT=grid.field_nT.values,walk_nT=walk.field_nT.values,ok=walk.ok.values)).to_csv(source,index=False)
    d=pd.read_csv(source)
    a=Canvas(1560,540,2)
    key(a,110,53,K,2,'Row 2');key(a,366,53,O,0,'177°')
    a.txt(115,131,'Row',26,K,bold=True)
    X=lambda i:132+60*(i-1)
    Y=lambda j:411-52*j
    for row,h in enumerate([0,1,2,3.25,4.75]):
        a.txt(72,Y(h),row+1,23,M,'mm')
        for k in range(1,11):a.dot(X(k),Y(h),4.1,'#9ba9b6')
    for k in range(1,11):a.txt(X(k),448,k,23,M,'mm')
    a.txt(400,498,'Station',26,K,'mm')
    # Archived line starts at (10.1, 0.8) in station units and heads 177 degrees.
    for j,c in enumerate([K,O]):
        p=[(X(10+.1*j-k*np.cos(np.deg2rad(3*j))),Y(1-.2*j+k*np.sin(np.deg2rad(3*j)))) for k in range(10)]
        a.line(p,c,3.5)
        for x,y in p:a.dot(x,y,6.7,W if not j else c,c if not j else W,2)
    key(a,879,53,K,2,'Map');key(a,1080,53,B,0,'Walk')
    a.dot(1310,53,7,W,B,3);a.txt(1331,53,'Flagged',26,B)
    X,Y=axes(a,884,1490,164,411,list(range(1,11)),[41860,41880,41900,41920,41940],'Reading','Total field (nT)')
    a.line([(X(k+1),Y(z)) for k,z in enumerate(d.grid_nT)],K,3)
    for k,r in enumerate(d.itertuples()):
        a.dot(X(k+1),Y(r.grid_nT),6,W,K,2)
        a.dot(X(k+1),Y(r.walk_nT),7.5,B if r.ok else W,B,2.7)
    save(a,'ppm-line-test')
if __name__=='__main__':rates();drone();line()

