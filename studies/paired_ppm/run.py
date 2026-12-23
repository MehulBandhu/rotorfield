from model import *
from concurrent.futures import ProcessPoolExecutor
import time,sys,hashlib
from collections import defaultdict
MODES=['Plan','INS','VIO']
REF=['Lite','1Hz-10','5Hz-25']
def score(w,a,label,kind,speed,case,reads):
    rid,draw,_=w['seed']
    err=a[:,:2]-w['truth'];e=np.linalg.norm(err,axis=1)
    vx,vy,c=a[:,2:5].T
    assert np.all(vx*vy-c*c>0)
    md2=(vy*err[:,0]**2+vx*err[:,1]**2-2*c*err[:,0]*err[:,1])/(vx*vy-c*c)
    region=(w['t']>=60)&(w['s']<=9000)
    return [rid,draw,speed,case,MODES[kind],label,e[-1],np.median(e[region]),np.max(e),np.mean(e>200),int(e[-1]>200),int(md2[-1]>5.991),np.mean(md2>5.991),
            reads,a[-1,5],*[e[5*k] for k in (1,5,10,20,30,60)],e[np.searchsorted(w['t'],.48*w['t'][-1]+30)],np.std(w['spatial']),np.std(w['platform'])]
COLS='route draw speed case method sensor end enroute maximum time_over200 end_over200 outside95 time_outside95 received used t1 t5 t10 t20 t30 t60 outage_end spatial_sd aircraft_sd'.split()
def trial(job):
    rid,draw=job; rows=[]; traces={}
    for speed in (15,5,25):
        w=world(rid,draw,speed)
        baseline=w['motion']
        sensor=readings(w,full=speed==15)
        for case in (['base','outage','burst','quiet','strong'] if speed==15 else ['base']):
            if case in ('quiet','burst','strong'): readings_case=readings(w,case,full=False)
            else: readings_case=sensor
            for kind,m in enumerate(baseline):
                if case=='outage':
                    if kind!=2: continue
                    mask=(w['t']>=.48*w['t'][-1])&(w['t']<.48*w['t'][-1]+30)
                    m=(m[0],m[1].copy());m[1][mask,2:]=np.nan
                modes=(list(sensor) if speed==15 and case=='base' else REF)
                for label in ['none']+modes:
                    q=None if label=='none' else readings_case[label]
                    count=0 if q is None else np.isfinite(q[:,0]).sum()
                    a=filt(m,q,kind,speed)
                    rows.append(score(w,a,label,kind,speed,case,count))
                    if speed==15 and case=='base' and label in ['none']+REF:
                        err=np.linalg.norm(a[:,:2]-w['truth'],axis=1)
                        v=np.interp(np.linspace(0.,10000.,501),w['s'],err)
                        assert np.isfinite(v).all()
                        traces[MODES[kind]+label]=np.r_[v,err[:301]].astype('f')
                    if draw==0 and label=='none' and speed==15 and case=='base':
                        off=sensor['5Hz-25'].copy();off[:,0]=np.nan
                        assert np.array_equal(a,filt(m,off,kind,speed))
    return rows,traces
def freeze():
    base=Path(__file__).parent
    files=[base/i for i in ('fusion.cpp','model.py','run.py','linecheck.py','prepare.py','wave.py','METHOD.md')]
    files+=[R/i for i in ('routes.csv','source.json','bank.npy','withheld.npz','fusion.dylib')]
    return {str(p.relative_to(base)):hashlib.sha256(p.read_bytes()).hexdigest() for p in files}
if __name__=='__main__':
    split=sys.argv[1]; assert split in ['dev','test']
    if split=='test':
        record=R/'frozen.json'
        if not record.exists():record.write_text(json.dumps(freeze(),indent=2))
        assert freeze()==json.loads(record.read_text())
    jobs=[(i,k) for i in (range(20) if split=='dev' else range(20,120)) for k in range(5)]
    t=time.monotonic();out=[];curves=defaultdict(list)
    with ProcessPoolExecutor(4) as pool:
        for j,(rows,tracks) in enumerate(pool.map(trial,jobs)):
            out.extend(rows)
            for k,v in tracks.items():curves[k].append(v)
            if j%25==0:print(split,j+1,len(out),round(time.monotonic()-t,1),flush=True)
    data=pd.DataFrame(out,columns=COLS)
    assert len(data)==103*len(jobs) and data.isna().sum().sum()==0
    data.to_csv(R/(split+'.csv'),index=False)
    np.savez_compressed(R/(split+'.npz'),**curves)
    b=data[(data.speed==15)&(data.case=='base')]
    print(b.groupby(['method','sensor'])[['end','t60']].median().round(2))
    print('INS RMS',np.sqrt(np.mean(b[(b.method=='INS')&(b.sensor=='none')].filter(regex='^t[0-9]').values**2,axis=0)))
    print('elapsed',round(time.monotonic()-t,1))

