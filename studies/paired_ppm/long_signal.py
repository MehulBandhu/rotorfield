"""Signal sensitivity ONLY. No observations from a flight-ready TEMPOL toroid are available."""
from pathlib import Path
import numpy as np,pandas as pd,ast,json
from scipy.fft import fft,fftfreq,next_fast_len
from types import SimpleNamespace
R=Path(__file__).parent/'results'/'long';R.mkdir(exist_ok=True)
old=R.parents[2]/'ppm_speed_study'
tree=ast.parse((old/'ppm_waveform.py').read_text())
for node in tree.body:
    if isinstance(node,ast.FunctionDef) and node.name in ['signals','estimate']:
        exec(compile(ast.Module(body=[node],type_ignores=[]),'ppm_waveform.py','exec'))
GAMMA=.04257638543;FS=512.;BMAIN=43000.
noise=pd.read_csv(old/'realistic_navigation/results/waveform_calibration.csv').noise_complex_rms.iloc[2]
T1=[0,0,0];T2=[0,0,0];FLOOR=[0,0,0]
q=SimpleNamespace(CASES=[None,None,('toroid',1.,.42,.5,0.)])
def draw(rate,b):
    # Treat relaxation-rate increments as approximately equal. Retain extra dephasing in T2*.
    T1[2]=1/(1/1.5+rate)
    T2[2]=1/(1/1.2+rate+.6)
    t,y=signals(2,0,0,noise,2026122200+b,n=512,buffer=False)
    v,qual=estimate(y,t,T2[2],4500)
    w=np.exp(-2*t/T2[2]);mu=w@t/w.sum()
    # Time centroid for a least squares frequency fit to a linear chirp.
    k=w*(t-mu);tc=(k@t**2)/(2*(k@t))
    return np.column_stack([v-300,qual]),.55-tc
if __name__=='__main__':
    rows=[]
    for rate in [0.,.5,1.,1.5,2.,2.5,3.,3.5,4.,5.,6.]:
        a=np.vstack([draw(rate,i)[0] for i in range(4)])
        rows.append([rate,T1[2],T2[2],np.sqrt(np.mean(a[:,0]**2)),np.mean(a[:,1]<.5)])
    d=pd.DataFrame(rows,columns='extra_rate_s_inv t1_s t2star_s rms_nt flagged'.split())
    d.to_csv(R/'relaxation.csv',index=False);print(d)
    best=d.loc[d.rms_nt.idxmin()].extra_rate_s_inv
    a=np.vstack([draw(best,i)[0] for i in range(10,42)])
    lag=draw(best,10)[1]
    data=dict(increment=best,t1=T1[2],t2=T2[2],lag=lag,noise=noise,sd=a[:,0].std(),rms=np.sqrt(np.mean(a[:,0]**2)),p95=np.percentile(abs(a[:,0]),95),n=len(a),flagged=int((a[:,1]<.5).sum()))
    print(data)
    (R/'signal.json').write_text(json.dumps(data,indent=2))
    np.save(R/'receiver.npy',a)

