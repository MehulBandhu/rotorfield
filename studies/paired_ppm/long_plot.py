"""Median horizontal position error vs distance. No smoothing or censored trajectories."""
from figure import *
d=pd.read_csv(OUT.parent/'evidence/ppm-20km-distance.csv')
x=d.distance_m.to_numpy()/1000
a=Canvas(1600,660,2)
teal='#526d67'
def legend(l,col,name,marker):
    y=104
    a.line([(l,y),(l+52,y)],col,4)
    a.mark(l+26,y,col,marker,8)
    a.txt(l+68,y,name,26,col,bold=True)
def panel(l,r,maxval,dy,unit,cols):
    a.txt(l,42,'Median error ('+unit+')',29,K,bold=True)
    X=lambda v:l+(r-l)*v/20
    Y=lambda v:530-365*v/maxval
    for i in range(0,maxval+1,dy):
        y=Y(i)
        a.line([(l,y),(r,y)],L if i else M,1.6)
        a.txt(l-16,y,i,24,M,'rm')
    for t in (0,5,10,15,20):
        a.txt(X(t),563,t,25,M,'mm')
    a.txt((l+r)*.5,618,'Distance (km)',27,K,'mm')
    for label,col,mark in cols:
        f=d[label+'_P50_m'].to_numpy()/(1000 if unit=='km' else 1)
        assert max(f)<=maxval
        a.line(np.column_stack([X(x),Y(f)]),col,3.6)
        for i in range(250,1001,250):
            a.mark(X(x[i]),Y(f[i]),col,mark,7.5)
        a.txt(r+18,Y(f[-1]),f'{f[-1]:.0f}' if unit=='m' else f'{f[-1]:.1f}',26,col,bold=True)
legend(92,O,'VIO',0);legend(248,B,'VIO + PPM',1);legend(484,teal,'Plan + PPM',0)
legend(897,K,'IMU',0);legend(1090,B,'IMU + PPM',1)
panel(92,705,160,40,'m',[('Plan_T',teal,0),('VIO_none',O,0),('VIO_T',B,1)])
panel(897,1500,40,10,'km',[('IMU_none',K,0),('IMU_T',B,1)])
a.im.save(OUT/'ppm-distance.png')
a.im.resize((960,396),Image.Resampling.LANCZOS).save(R/'long/distance.png')

