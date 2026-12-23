"""Flight47-only exploratory calibration, frozen before44/45 transfer evaluation."""
from pathlib import Path
import ast,json,hashlib
import numpy as np
import pandas as pd
from scipy import signal
from scipy.optimize import least_squares
from scipy.spatial import cKDTree

ROOT=Path(__file__).resolve().parent;O=ROOT/'results';FS=20.
BASE=ROOT.parent;old=BASE/'airborne_tl_study'
# Reuse audited functions without running their previous study.
def take(path,names):
 tree=ast.parse(path.read_text());exec(compile(ast.Module(body=[x for x in tree.body if isinstance(x,ast.FunctionDef) and x.name in names],type_ignores=[]),str(path),'exec'),globals())
take(old/'analyze_airborne_tl.py',['features','fit','diagnose','cv_folds','filter_band'])
take(BASE/'calibration_0038/analyze.py',['sphere','transform'])
take(BASE/'calibration_0038/revised_calibration.py',['solve'])
staticpath=BASE/'calibration_0038/results/revised_calibration/model.json';static=json.loads(staticpath.read_text());W=np.array(static['parameters'])
oldmodel=json.loads((old/'results/candidate_41_42_model.json').read_text())['tl_residual']
oldU=np.load(old/'results/pooled_41_42_training_design.npz')['full_features'][:,:3]
protocol=json.loads((ROOT/'CALIBRATION_PROTOCOL.json').read_text());RIDGES=protocol['cross_validation']['ridge_grid']

def prepare(n):
 d=pd.read_csv(O/f'flight_{n}_native.csv');valid=d[['bx_ut','by_ut','bz_ut','discharge_a']].notna().all(axis=1);z=d[valid]
 assert z.t.diff().dropna().max()<.1
 fine=np.arange(np.ceil(z.t.iloc[0]*40),np.floor(z.t.iloc[-1]*40))/40
 values=np.column_stack([np.interp(fine,z.t,z[c]) for c in ['bx_ut','by_ut','bz_ut','discharge_a']])
 values=signal.sosfiltfilt(signal.butter(6,8,fs=40,output='sos'),values,axis=0)[::2];t=fine[::2];v=values[:,:3];I=values[:,3]
 vc=(v-W[:3])@transform(W).T;xr,ur=features(v,I);xc,uc=features(vc,I)
 yr=np.linalg.norm(v,axis=1)*1000;yc=np.linalg.norm(vc,axis=1)*1000
 h=np.interp(t,d.t,d.height_m);armed=np.interp(t,d.t,d.armed);span=np.interp(t,d.t,d.in_flight_span.astype(float))>.99
 return dict(native=d,t=t,v=v,I=I,h=h,armed=armed,test=(h>=2)&(armed>.99)&(I>12)&span,
    yr=yr,yc=yc,xr=xr,xc=xc,ur=ur,uc=uc,bxr=filter_band(xr),bxc=filter_band(xc),byr=filter_band(yr),byc=filter_band(yc))

# Only source47 is loaded for model/penalty decisions.
a=prepare(47);d=a['native'];rows=[];gates={.6:np.zeros(len(a['t']),bool),1.:np.zeros(len(a['t']),bool)}
for lo in np.arange(0,np.floor(d.t.max())-29,5):
 s=d[d.t.between(lo,lo+30,inclusive='left')];xy=s[['east_m','north_m']].dropna().to_numpy()
 radial=np.max(np.linalg.norm(xy-np.median(xy,axis=0),axis=1)) if len(xy) else np.inf
 fields=['height_m','discharge_a','armed','roll_deg','pitch_deg','yaw_deg','gps_speed_m_s']
 common=dict(count=len(s)>=1000,coverage=s[fields].notna().all(axis=1).mean()>=.95,gaps=s.t.diff().max()<=.1,
    power=(s.armed==1).all() and (s.discharge_a>12).all(),height=s.height_m.quantile(.1)>=1.5 and s.height_m.median()>=2,
    gps=s.gps_speed_m_s.median()<=.5 and len(xy)>=.9*len(s) and radial<=3 and s.gps_hacc_m.median()<=3)
 spread=float(s.height_m.quantile(.9)-s.height_m.quantile(.1));hm=float(s.height_m.median())
 for limit in [.6,1.]:
  ok=all(common.values()) and spread<=limit
  rows.append(dict(start_s=float(lo),end_s=float(lo+30),height_tolerance_m=limit,accepted=ok,height_m=hm,height_spread_m=spread,
      gps_radial_m=float(radial),yaw_span_deg=float(s.yaw_deg.max()-s.yaw_deg.min()),failed=';'.join(k for k,v in common.items() if not v)+(' height_spread' if spread>limit else '')))
  if ok:gates[limit]|=(a['t']>=lo)&(a['t']<lo+30)&(abs(a['h']-hm)<=.6)
scan=pd.DataFrame(rows);scan.to_csv(O/'flight47_calibration_scan.csv',index=False)
train=gates[1.]&a['test'];a['train']=train;folds=cv_folds(a['t'],train)
ss=np.flatnonzero(np.diff(np.r_[False,train,False].astype(int))==1);ee=np.flatnonzero(np.diff(np.r_[False,train,False].astype(int))==-1)
runs=[[float(a['t'][i]),float(a['t'][j-1]+1/FS)] for i,j in zip(ss,ee)]
info=dict(strict_eligible_windows=int(scan[(scan.height_tolerance_m==.6)&scan.accepted].shape[0]),
    exploratory_eligible_windows=int(scan[(scan.height_tolerance_m==1)&scan.accepted].shape[0]),unique_fit_s=float(train.sum()/FS),fit_runs_s=runs,cv_folds=len(folds),
    current_median_a=float(np.median(a['I'][train])) if train.any() else None,
    attitude_spans_deg={c:float(np.ptp(np.interp(a['t'][train],d.t,d[c]))) for c in ['roll_deg','pitch_deg','yaw_deg']} if train.any() else {})
print('Source47 eligibility',json.dumps(info),flush=True)
assert train.sum()>=800 and len(folds)>=2,'Insufficient exploratory47training samples/folds; do not fabricate a fit.'

MODELS={'raw_TL_static47':('raw',8),'raw_TL_full47':('raw',16),'residual_current47':('current',3),
 'residual_TL_static47':('cal',8),'residual_TL_full47':('cal',16),'residual_TL_full_current47':('cal',19)}
def xfor(a,name,band=False):
 kind,count=MODELS[name];x=a[('bx' if band else 'x')+('r' if kind=='raw' else 'c')]
 return x[:,16:19] if kind=='current' else x[:,:count]
def yfor(a,name,band=False):return a[('by' if band else 'y')+('r' if MODELS[name][0]=='raw' else 'c')]

CV=[];frozen={};foldrows=[];nullsse=sum(float(np.sum(a['byc'][te]**2)) for _,_,te in folds);cvn=sum(int(te.sum()) for _,_,te in folds);null=np.sqrt(nullsse/cvn)
for name in MODELS:
 x=xfor(a,name,True);y=yfor(a,name,True);trial=[]
 for lam in RIDGES:
  sse=0.;count=0
  for group,tr,te in folds:
   beta,_=fit(x[tr],y[tr],lam);e=y[te]-x[te]@beta;sse+=float(e@e);count+=len(e)
   foldrows.append(dict(model=name,ridge=lam,fold=group,n=len(e),rmse_nt=float(np.sqrt(np.mean(e*e)))))
  trial.append((np.sqrt(sse/count),lam))
 score,lam=min(trial);beta,_=fit(x[train],y[train],lam);X=xfor(a,name)
 entry=dict(model=name,source_flight=47,ridge=lam,cv_band_rmse_nt=float(score),baseline_cv_band_rmse_nt=float(null),
    improvement_pct=float(100*(1-score/null)),coefficients=beta.tolist(),reference_feature_mean=X[train].mean(0).tolist(),
    diagnostic=diagnose(x[train]),raw_tl_training_anchor_nt=float((a['yr'][train]-a['yc'][train]).mean()) if MODELS[name][0]=='raw' else None)
 frozen[name]=entry;CV.append({k:v for k,v in entry.items() if k not in ['coefficients','reference_feature_mean','diagnostic','raw_tl_training_anchor_nt']})

# Independent nonlinear static candidates use powered47 only, with determinant-one gauge.
staticstatus=[];staticfold=[]
for kind in ['sphere47','ellipsoid47']:
 try:
  if kind=='sphere47':p,cond=sphere(a['v'][train]);status=dict(accepted=True,condition=cond);radius=float(p[3])
  else:p,status=solve(a['v'][train]);radius=float(np.exp(p[8]))
  status.update(model=kind,source_flight=47,parameters=p.tolist(),radius_ut=radius)
  if status['accepted']:frozen[kind]=status
  staticstatus.append(status)
 except Exception as e:staticstatus.append(dict(model=kind,accepted=False,error=str(e)));continue
 for group,tr,te in folds:
  try:
   if kind=='sphere47':fp,_=sphere(a['v'][tr]);value=np.linalg.norm(a['v'][te]-fp[:3],axis=1);rr=fp[3];ok=True
   else:
    fp,st=solve(a['v'][tr]);value=np.linalg.norm((a['v'][te]-fp[:3])@transform(fp).T,axis=1);rr=np.exp(fp[8]);ok=st['accepted']
   staticfold.append(dict(model=kind,fold=group,accepted=bool(ok),n=int(te.sum()),rmse_constant_field_nt=float(np.sqrt(np.mean((value-rr)**2))*1000),mean_nt=float(value.mean()*1000)))
  except Exception as e:staticfold.append(dict(model=kind,fold=group,accepted=False,error=str(e)))

pd.DataFrame(CV).to_csv(O/'flight47_training_cv.csv',index=False);pd.DataFrame(foldrows).to_csv(O/'flight47_training_cv_folds.csv',index=False)
pd.DataFrame(staticfold).to_csv(O/'flight47_static_cv.csv',index=False)
choices=[x for x in CV if x['model'].startswith('residual_') and x['improvement_pct']>=10]
selected=min(choices,key=lambda x:x['cv_band_rmse_nt'])['model'] if choices else 'ellipsoid38_baseline'
info.update(selected_residual_model=selected,static_candidates=staticstatus,baseline_cv_band_rmse_nt=float(null))
(O/'flight47_calibration_assessment.json').write_text(json.dumps(info,indent=2))
(O/'flight47_frozen_models.json').write_text(json.dumps(frozen,indent=2))
freeze_hash=hashlib.sha256((O/'flight47_frozen_models.json').read_bytes()).hexdigest()
print('FROZEN47MODEL HASH',freeze_hash,'SELECTED',selected,flush=True)

# Load targets only after source calibration has been frozen.
DATA={47:a,44:prepare(44),45:prepare(45)};metrics=[];windowrows=[];predictions={}
for n,b in DATA.items():
 methods={'raw':b['yr'],'ellipsoid38':b['yc'],
    'old_residual4142':b['yc']-(b['xc']-np.array(oldmodel['reference_feature_mean']))@np.array(oldmodel['coefficients'])}
 for name,e in frozen.items():
  if name=='sphere47':methods[name]=np.linalg.norm(b['v']-np.array(e['parameters'])[:3],axis=1)*1000
  elif name=='ellipsoid47':
   p=np.array(e['parameters']);methods[name]=np.linalg.norm((b['v']-p[:3])@transform(p).T,axis=1)*1000
  else:
   pred=yfor(b,name)-(xfor(b,name)-np.array(e['reference_feature_mean']))@np.array(e['coefficients'])
   if name.startswith('raw_'):pred-=e['raw_tl_training_anchor_nt']
   methods[name]=pred
 predictions[n]=methods
 near=cKDTree(a['uc'][train]).query(b['uc'])[0];angle=np.degrees(2*np.arcsin(np.clip(near/2,0,1)))
 oldnear=cKDTree(oldU).query(b['uc'])[0];oldangle=np.degrees(2*np.arcsin(np.clip(oldnear/2,0,1)))
 selected_windows=pd.read_csv(O/f'flight_{n}_quiet_selection.csv')
 qualified=selected_windows[(selected_windows.height_m>=2)&(selected_windows.gyro_rms_deg_s<=20)&(selected_windows.roll_sd_deg<=2.5)&(selected_windows.pitch_sd_deg<=2.5)&(selected_windows.yaw_sd_deg<=3)&(selected_windows.current_sd_a<=.8)&(selected_windows.height_p90_p10_m<=.2)&(selected_windows.range_valid_fraction>=.9)&(selected_windows.gps_speed_m_s<=.35)].sort_values('height_m',ascending=False).head(3)
 for name,pred in methods.items():
  bf=filter_band(pred)
  for tag,mask in [('height_ge2m',b['test']),('height_ge5m',b['test']&(b['h']>=5)),('height_ge10m',b['test']&(b['h']>=10))]:
   if mask.sum()<100:continue
   metrics.append(dict(flight=n,method=name,phase=tag,is_source=n==47,n=int(mask.sum()),duration_s=float(mask.sum()/FS),
     mean_nt=float(pred[mask].mean()),sd_nt=float(pred[mask].std(ddof=1)),band_rms_nt=float(np.sqrt(np.mean(bf[mask]**2))),
     baseline_sd_nt=float(b['yc'][mask].std(ddof=1)),mean_shift_nt=float((pred[mask]-b['yc'][mask]).mean()),
     within5deg_of47_fraction=float((angle[mask]<=5).mean()),within5deg_of_old4142_fraction=float((oldangle[mask]<=5).mean())))
  for r in qualified.itertuples():
   mask=(b['t']>=r.start_s)&(b['t']<r.end_s);v=pred[mask]
   windowrows.append(dict(flight=n,start_s=r.start_s,end_s=r.end_s,height_m=r.height_m,gyro_rms_deg_s=r.gyro_rms_deg_s,
      strict=bool(r.accepted),method=name,is_source=n==47,mean_nt=float(v.mean()),sd_nt=float(v.std(ddof=1)),n=len(v)))
 export=pd.DataFrame(dict(t=b['t'],height_m=b['h'],current_a=b['I'],evaluation_mask=b['test']))
 for name,pred in methods.items():export[name]=pred
 export.to_csv(O/f'flight_{n}_candidate_series.csv',index=False)

pd.DataFrame(metrics).to_csv(O/'transfer_metrics.csv',index=False);pd.DataFrame(windowrows).to_csv(O/'high_lower_motion_windows.csv',index=False)
# Conditional residual-model block sensitivity, without refitting to targets.
bootrows=[]
if selected!='ellipsoid38_baseline':
 e=frozen[selected];rng=np.random.default_rng(474445);draws=[]
 for seconds in [6,12]:
  length=int(seconds*FS);ids=np.flatnonzero(train);starts=np.array([i for i in ids if i+length<=len(train) and train[i:i+length].all()])
  if not len(starts):continue
  for _ in range(80):
   ix=np.concatenate([np.arange(i,i+length) for i in rng.choice(starts,int(np.ceil(len(ids)/length)),replace=True)])[:len(ids)]
   beta,_=fit(xfor(a,selected,True)[ix],yfor(a,selected,True)[ix],e['ridge']);draws.append((seconds,beta))
 for n,b in DATA.items():
  if n==47:continue
  for phase,mask in [('height_ge2m',b['test']),('height_ge10m',b['test']&(b['h']>=10))]:
   if mask.sum()<100:continue
   values=np.array([yfor(b,selected)[mask]-(xfor(b,selected)[mask]-np.array(e['reference_feature_mean']))@beta for _,beta in draws])
   bootrows.append(dict(flight=n,method=selected,phase=phase,conditional_sd_low_nt=float(np.percentile(values.std(axis=1,ddof=1),2.5)),
    conditional_sd_high_nt=float(np.percentile(values.std(axis=1,ddof=1),97.5)),conditional_mean_low_nt=float(np.percentile(values.mean(axis=1),2.5)),conditional_mean_high_nt=float(np.percentile(values.mean(axis=1),97.5))))
 np.savez_compressed(O/'flight47_selected_bootstrap.npz',block_seconds=np.array([x[0] for x in draws]),coefficients=np.array([x[1] for x in draws]))
pd.DataFrame(bootrows).to_csv(O/'flight47_conditional_transfer_sensitivity.csv',index=False)
info.update(frozen_model_sha256=freeze_hash,configuration=json.loads((ROOT/'user_confirmations.json').read_text()),
    caveats=['No47window passes the prior0.6m height-stability screen. All47fits use the explicitlylooser1.0m exploratory screen pluspointwiseheightgate.',
    'No independentscalar reference orcertifiedconstantfield. Orientation andheightchanges mayconfound interference withrealfield.',
    'Incompleteclose metadata inallnewlogs; availableoriginalsequenceandpolarity continuity verified,unrecordedtailsunknown.',
    'FullTL features andtarget arederivedfromthesamevector sensor. RawTLfieldlevels useonly a47trainingmeananchorborrowedfromellipsoid38.',
    'Conditionalbootstrap fixesstatic38 calibration,model,ridge andgauge. It isnot totalabsoluteaccuracy.',
    '45haslittleyawvariation andis avaluabletest,butnotaninformativefullTLcalibration. Old4142extrapolations areflaggedbydirectioncoverage.'])
(O/'flight47_calibration_assessment.json').write_text(json.dumps(info,indent=2))
assert hashlib.sha256((O/'flight47_frozen_models.json').read_bytes()).hexdigest()==freeze_hash
print(pd.DataFrame(CV).round(2).to_string(index=False),flush=True)
print('STATIC47',json.dumps(staticstatus),flush=True)
print(pd.DataFrame(metrics)[lambda x:(x.flight.isin([44,45]))&(x.phase=='height_ge2m')][['flight','method','mean_nt','sd_nt','band_rms_nt','within5deg_of47_fraction','within5deg_of_old4142_fraction']].round(2).to_string(index=False),flush=True)
print('PASS:source-onlyfrozen47models,heldout44/45,sameevaluationmasks,explicitheightrelaxation,nofield-targettuning.',flush=True)
