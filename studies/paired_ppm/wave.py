"""Use the existing waveform estimator without importing archived navigation or creating its output folders."""
import numpy as np,pandas as pd
from pathlib import Path
from types import SimpleNamespace
from scipy.fft import fft,fftfreq,next_fast_len
import ast
R=Path(__file__).parent/'results'
old=R.parent.parent/'ppm_speed_study'
tree=ast.parse((old/'ppm_waveform.py').read_text())
for node in tree.body:
    if isinstance(node,ast.FunctionDef) and node.name in ['signals','estimate']:
        exec(compile(ast.Module(body=[node],type_ignores=[]),'ppm_waveform.py','exec'))
GAMMA=.04257638543;FS=512.;BMAIN=43000.
T1=[1.5,.25,.25];T2=[1.2,.35,.35];FLOOR=[.04,.5,.77]
noise=pd.read_csv(old/'realistic_navigation/results/waveform_calibration.csv').noise_complex_rms.iloc[2]
q=SimpleNamespace(CASES=[None,None,('timing',.2,.08,.1,10.)])
vals=[]
for b in range(16):
    t,y=signals(2,0,0,noise,2026122400+b,n=1024,buffer=False)
    v,quality=estimate(y,t,T2[2],4500)
    vals.append(np.column_stack([v-300,quality]))
bank=np.concatenate(vals)
np.save(R/'bank.npy',bank)
print('waveform errors',np.percentile(abs(bank[:,0]),[50,95]),np.sqrt((bank[:,0]**2).mean()))

