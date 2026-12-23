"""Rebuild 20 km replay from the common 10 km rendering template."""
from pathlib import Path
import sys
D=Path(__file__).parent
a=(D/'animate.py').read_text()
pairs=[
("np.linspace(-280,280,len(lut))","np.array([-4000,-700,-200,-50,0,50,200,700,4000])"),
("np.linspace(-280,280,round(S*390))","np.interp(np.linspace(0,8,round(S*390)),np.arange(9),[-4000,-700,-200,-50,0,50,200,700,4000])"),
("(1444,'−280','lm'),(1639,'0','mm'),(1834,'+280','rm')","(1444,'−4000','mm'),(1541.5,'−200','mm'),(1639,'0','mm'),(1736.5,'200','mm'),(1834,'4000','mm')"),
("c.txt(x,587,b,22,M,align)","c.line([(x,561),(x,568)],M,1.4);c.txt(x,589,b,21,M,align)"),
("R/'example.npz'","R/'long/curvature/example.npz'"), ("R/'test.npz'","R/'long/curvature/curves.npz'"),
("'VIOnone','VIO5Hz-25'","'VIO_none','VIO_T'"), ("pop['VIO'+k][:,:501]","pop['VIO_'+k]"),
("['none','5Hz-25']","['none','T']"),('12200/H,355/H','22400/H,680/H'),
('int(xx)-9,int(yy)-9','int(xx)-16,int(yy)-16'),('iy+19,ix:ix+19','iy+33,ix:ix+33'),('iy+18-yy','iy+32-yy'),
('× 34.4','× 32.9'),('5 Hz     ·     σ = 25 nT','1 Hz     ·     σ = 1.18 nT'),
('range(0,11,2)','range(0,21,5)'),('tick/10.','tick/20.'),
('121,819,80','121,819,160'),('1073,1771,180','1073,1771,320'),
('progress*10000','progress*20000'),('[2000,50]','[4000,100]'),("['2 km','50 m']","['4 km','100 m']"),
('progress*500','progress*1000'),('qs/500','qs/1000'),('np.arange(501)','np.arange(1001)'),
('+(0 if j==0 else 10 if i==0 else -10)',''),('ppm-drift','ppm-20km'),
("R/f'frame-","R/'long'/f'frame-")]
for x,y in pairs:
    assert x in a,x
    a=a.replace(x,y)
if 'webp' in sys.argv:
    a=(D/'preview.py').read_text().replace('ppm-drift','ppm-20km').replace("R/'poster-check.png'","R/'long/poster-check.png'")
exec(compile(a,'long_replay','exec'))

