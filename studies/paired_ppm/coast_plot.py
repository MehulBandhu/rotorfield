from figure import *
ar=np.load(R/'test.npz')
a=Canvas(1600,624,2)
for i,(label,c) in enumerate([('IMU',O),('IMU + PPM',B)]):
    x=93+i*207;a.line([(x,52),(x+60,52)],c,4);a.txt(x+83,52,label,27,c,bold=True)
a.txt(1520,52,'5 Hz    ·    σ = 25 nT    ·    n = 500',26,M,'rm')
for j,high in enumerate([250.,500.]):
    l=102+j*782;r=l+620
    a.txt(l,123,['P50   (m)','P95   (m)'][j],28,K,bold=True)
    for tick in np.linspace(0,high,6):
        y=495-316*tick/high
        a.line([(l,y),(r,y)],L if tick else M,1.5);a.txt(l-18,y,int(tick),23,M,'rm')
    for x in range(0,61,10):
        a.txt(l+x/60*(r-l),531,str(x),24,M,'mm')
    a.txt((l+r)/2,581,'t  (s)',26,K,'mm')
    for i,(key,col) in enumerate([('INSnone',O),('INS5Hz-25',B)]):
        vals=np.percentile(ar[key][:,-301:],[50,95][j],axis=0)
        xy=np.stack([np.linspace(l,r,len(vals)),495-316*vals/high],axis=1)
        a.line(xy,col,3.5);a.dot(*xy[-1],6.7,col,W,1.5)
        a.txt(r+13,xy[-1,1]+(0 if j==0 else -12 if i else 12),int(round(vals[-1])),22,col,bold=True)
a.im.save(OUT/'ppm-coast.png')
a.im.resize((1000,390),Image.Resampling.LANCZOS).save(R/'coast-preview.png')
