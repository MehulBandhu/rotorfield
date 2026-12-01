"""Absolute-nT uncertainty learned on six independent development patches.
The calibration uses only available survey features; no final-test residual enters it.
"""
import os
os.environ['OPENBLAS_NUM_THREADS']='1';os.environ['OMP_NUM_THREADS']='1'
import json,argparse
import numpy as np,pandas as pd
from scipy.optimize import least_squares,minimize_scalar
from scipy.ndimage import map_coordinates
from settings import R,CASES
from prepare import filename
BINS=np.array([0,.200001,.400001,.800001,1.600001,3.200001,6.400001,25.6])
METHODS=['linear','gaussian','neural']
def features(amp,grad,depth,frac,geometry):
 d=np.asarray(depth);ld=np.log1p(d/.2);a=np.log(max(amp,1.));g=np.log(max(grad,1.));return np.stack([np.ones_like(d),np.full_like(d,a),np.full_like(d,g),ld,ld*ld,np.full_like(d,frac),np.full_like(d,float(geometry=='checkerboard')),np.full_like(d,float(geometry=='corridor')),np.full_like(d,float(geometry=='lines')),a*ld,g*ld],axis=-1)
def predict_sigma(d,c,geometry):
 X=features(float(d['amplitude']),float(d['gradient']),d['depth'],float(d['missing_fraction']),geometry);v=np.maximum(.5,np.exp(np.clip(X@np.array(c['coef']),-4,9))*c['scale']);return np.where(d['hidden'],v,0.)
def fit(X,y):
 ridge=np.eye(X.shape[1])*.15;ridge[0,0]=.001
 return least_squares(lambda b:np.r_[X@b-y,ridge@b],np.zeros(X.shape[1]),loss='soft_l1',f_scale=.5,max_nfev=150).x

def main():
 records={};summary=[]
 for method in METHODS:
  xs=[];ys=[];geos=[];maps=[]
  for geo in range(6):
   for rep in range(8):
    for case in CASES:
     d=np.load(filename('cal',geo,rep,case['id']));h=d['hidden'];err=d[method]-d['truth200'];dep=d['depth'];idx=np.clip(np.searchsorted(BINS,dep,side='left')-1,0,len(BINS)-2)
     for b in range(len(BINS)-1):
      k=h&(idx==b)
      if k.sum()<4:continue
      depth=float(np.mean(dep[k]));xs.append(features(float(d['amplitude']),float(d['gradient']),np.array(depth),float(d['missing_fraction']),case['geometry']));ys.append(np.log(max(.5,float(np.sqrt(np.mean(err[k]**2))))));geos.append(geo)
     if rep in [0,3,6]:maps.append((geo,case,dict(d)))
  X=np.array(xs);y=np.array(ys);geos=np.array(geos);coef=fit(X,y);loo={g:fit(X[geos!=g],y[geos!=g]) for g in range(6)};ratios=[]
  for geo,case,d in maps:
   h=d['hidden'];f=features(float(d['amplitude']),float(d['gradient']),d['depth'],float(d['missing_fraction']),case['geometry']);sigma=np.maximum(.5,np.exp(np.clip(f@loo[geo],-4,9)));r=(abs(d[method]-d['truth200'])/sigma)[h];ratios.extend(r[::max(1,len(r)//800)].tolist())
  scale=float(np.quantile(ratios,.95)/1.95996398454);c=dict(coef=coef.tolist(),scale=scale,fit_patches=6,calibration='leave-one-geographic-patch-out 95% absolute-residual scaling',bins=BINS.tolist());correlations={}
  for geo,case,d in maps:
   sig=predict_sigma(d,c,case['geometry']);h=d['hidden'];u=np.divide(d[method]-d['truth200'],sig,out=np.zeros_like(sig),where=sig>0)
   for step in [1,2,4,8,16]:
    vals=[]
    for dy,dx in [(0,step),(step,0)]:
     k=h[dy:,dx:]&h[:128-dy,:128-dx];a=u[dy:,dx:][k];b=u[:128-dy,:128-dx][k];den=float(np.sqrt((a@a)*(b@b)))
     if den>0:vals.append(float(a@b)/den)
    if vals:correlations.setdefault((geo,step*.2),[]).append(float(np.mean(vals)))
  lag=[];rho=[]
  for dist in [.2,.4,.8,1.6,3.2]:
   bygeo=[float(np.mean(correlations[(g,dist)])) for g in range(6) if (g,dist) in correlations]
   if bygeo:lag.append(dist);rho.append(float(np.mean(bygeo)))
  lag=np.array(lag);rho=np.array(rho);best=None
  for short in [.1,.2,.4,.8]:
   for long in [.8,1.6,3.2,6.4,12.8]:
    if long<=short:continue
    opt=minimize_scalar(lambda w:np.mean((w*np.exp(-lag/short)+(1-w)*np.exp(-lag/long)-rho)**2),bounds=(0,1),method='bounded');candidate=(float(opt.fun),short,long,float(opt.x))
    if best is None or candidate[0]<best[0]:best=candidate
  c.update(lengths_km=[.127255,best[1],best[2]],mix=best[3],correlation_lags_km=lag.tolist(),correlation=rho.tolist());records[method]=c;print(method,c,flush=True)
 # Sub-grid interpolation and survey noise are kept separate from additional gap-fill error.
 W=np.load(R/'data/windows.npz');rms=[];ax=np.arange(255)/2;yy,xx=np.meshgrid(ax,ax,indexing='ij');yy0,xx0=np.meshgrid(np.arange(255)+.5,np.arange(255)+.5,indexing='ij')
 for geo in range(6):
  d=np.load(filename('cal',geo,0,0));err=map_coordinates(W['cal_native'][geo],[yy0,xx0],order=1)-map_coordinates(d['full'],[yy,xx],order=1);rms.append(float(np.sqrt(np.mean(err**2))))
 records['background']=dict(sigma_nT=float(np.sqrt(20**2+np.mean(np.array(rms)**2))),length_km=.127255,subgrid_rms_by_calibration_patch_nT=rms)
 (R/'calibration.json').write_text(json.dumps(records,indent=2))
 # Independent geography checks; these residuals are not used to fit the uncertainty model.
 for geo in range(3):
  for rep in range(4):
   for case in CASES:
    d=np.load(filename('validation',geo,rep,case['id']));h=d['hidden']
    for method in METHODS:
     sig=predict_sigma(d,records[method],case['geometry']);e=d[method]-d['truth200'];summary.append(dict(geo=geo,rep=rep,case=case['id'],method=method,rmse_nT=float(np.sqrt(np.mean(e[h]**2))),sigma_nT=float(np.median(sig[h])),coverage95=float(np.mean(abs(e[h])<=1.95996398454*sig[h]))))
 pd.DataFrame(summary).to_csv(R/'validation/field_uncertainty_validation.csv',index=False);print('BACKGROUND',records['background'],flush=True)
if __name__=='__main__':main()
