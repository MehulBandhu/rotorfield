"""Study geometry and stable read-only inputs; no dependency on old study scripts."""
import os,sys
os.environ['OPENBLAS_NUM_THREADS']='1';os.environ['OMP_NUM_THREADS']='1'
from pathlib import Path
import numpy as np
R=Path(__file__).resolve().parent;P=R.parent;PROJECT=Path.home()/'Projects/orca-magnav-drive';ARCHIVE=PROJECT.parent/'orca-magnav-drive_removed_20261129';sys.path.insert(0,str(PROJECT/'mappredict/src'))
def source(name):
 p=PROJECT/name
 return p if p.exists() else ARCHIVE/name
SIDES=[.8,1.6,2.4,3.2,4.8,6.4,8.]
CASES=[dict(id=i,geometry=g,side_km=s) for i,(g,s) in enumerate([(g,s) for g in ['checkerboard','square'] for s in SIDES]+[('corridor',s) for s in [3.2,6.4,8.]]+[('lines',s) for s in [.4,.8,1.6,3.2]])]
def eligible(mask,n=128):
 c=np.pad(mask.astype(np.int64),((1,0),(1,0))).cumsum(0).cumsum(1);return np.argwhere(c[n:,n:]-c[:-n,n:]-c[n:,:-n]+c[:-n,:-n]==n*n)
def hidden(case,theta=0.,phase=(0.,0.),center=(12.8,12.8),jitter=(0.,0.)):
 yy,xx=np.mgrid[:128,:128];x=xx*.2-center[0];y=yy*.2-center[1];s=case['side_km'];tp=int(round(s/.2))
 if case['geometry']=='checkerboard':return (((xx+int(phase[0]*2*tp))//tp+(yy+int(phase[1]*2*tp))//tp)%2)==0
 if case['geometry']=='lines':return (((xx if phase[1]<.5 else yy)+int(phase[0]*tp))%tp)!=0
 u=x*np.cos(theta)+y*np.sin(theta);v=-x*np.sin(theta)+y*np.cos(theta);mid=-5+s/2+jitter[0];width=s if case['geometry']=='square' else .8
 return (abs(u-mid)<s/2)&(abs(v-jitter[1])<width/2)
