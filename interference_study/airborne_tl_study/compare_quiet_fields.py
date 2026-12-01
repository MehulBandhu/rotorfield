"""Frozen-model comparisons on identical height/motion-selected windows."""
from pathlib import Path
import json,hashlib,itertools,zipfile
import numpy as np
import pandas as pd
from scipy import signal
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.ticker import AutoMinorLocator,FuncFormatter

ROOT=Path(__file__).resolve().parent;O=ROOT/'results';DEST=ROOT/'quiet_comparison'
CAL=ROOT.parent/'calibration_0038/results/revised_calibration';FS=20.
static=json.loads((CAL/'model.json').read_text());W=np.array(static['parameters'])
models=json.loads((O/'models.json').read_text());pooled=json.loads((O/'pooled_models.json').read_text())
elig=json.loads((O/'telemetry_eligibility.json').read_text());natives={};D={}
SOURCES={n:(O/'flight_37_native.csv' if n==37 else ROOT.parent/f'flights_0041_0043/results/flight_{n}_native.csv') for n in [37,41,42,43]}

def matrix(w):return np.array([[np.exp(w[3]),w[5],w[6]],[0,np.exp(w[4]),w[7]],[0,0,np.exp(-w[3]-w[4])]])
def band(x):return signal.sosfiltfilt(signal.butter(3,[.1,.9],fs=FS,btype='bandpass',output='sos'),x,axis=0)
def features(v,I):
    u=v/np.linalg.norm(v,axis=1)[:,None]
    sm=signal.sosfiltfilt(signal.butter(3,3,fs=FS,output='sos'),u,axis=0)
    du=np.gradient(sm,1/FS,axis=0);du-=u*np.sum(u*du,axis=1)[:,None]
    x,y,z=u.T
    return np.c_[u,40*np.column_stack([x*x-z*z,y*y-z*z,2*x*y,2*x*z,2*y*z]),
        40*np.column_stack([u[:,i]*du[:,j] for i in range(3) for j in range(3) if(i,j)!=(2,2)]),(I-20)[:,None]*u]
def fit(x,y,lam):
    scale=np.maximum(np.sqrt(np.mean(x*x,axis=0)),1e-10);z=x/scale
    if lam==0:b=np.linalg.lstsq(z,y,rcond=1e-10)[0]
    else:b=np.linalg.solve(z.T@z/len(z)+lam*np.eye(z.shape[1]),z.T@y/len(z))
    return b/scale

for n,p in SOURCES.items():
    d=pd.read_csv(p);natives[n]=d
    good=d[['bx_ut','by_ut','bz_ut','discharge_a']].notna().all(axis=1);z=d[good]
    fine=np.arange(np.ceil(z.t.iloc[0]*40),np.floor(z.t.iloc[-1]*40))/40
    v=np.column_stack([np.interp(fine,z.t,z[c]) for c in ['bx_ut','by_ut','bz_ut','discharge_a']])
    v=signal.sosfiltfilt(signal.butter(6,8,fs=40,output='sos'),v,axis=0)[::2]
    t=fine[::2];rawv=v[:,:3];I=v[:,3];vc=(rawv-W[:3])@matrix(W).T
    train=np.zeros(len(t),bool)
    for a,b in next(x for x in elig if x['flight']==n)['calibration_runs_s']:
        train|=(t>=a-1e-8)&(t<b-1e-8)
    D[n]=dict(t=t,raw=rawv,I=I,cal=vc,total=np.linalg.norm(vc,axis=1)*1000,
        features=features(vc,I),rawfeatures=features(rawv,I),train=train)

# Highest three of the prior motion selections per flight; no reselection by field.
windows=[]
q=pd.read_csv(O/'flight_37_quiet_windows.csv').sort_values('height_m',ascending=False).head(3)
sel=pd.read_csv(O/'flight_37_quiet_selection.csv').set_index('start_s')
for r in q.itertuples():
    windows.append(dict(flight=37,start_s=r.start_s,end_s=r.end_s,height_m=r.height_m,strict=True,
        gyro_rms_deg_s=float(sel.loc[r.start_s,'gyro_rms_deg_s']),purpose='highest_strict'))
prior=pd.read_csv(ROOT.parent/'flights_0041_0043/results/gps_comparison/selected_windows.csv')
for n in [41,42,43]:
    selected=prior[prior.flight==n].sort_values('height_m',ascending=False).head(3)
    for r in selected.itertuples():windows.append(dict(flight=n,start_s=r.start_s,end_s=r.end_s,height_m=r.height_m,
        strict=bool(r.original_strict),gyro_rms_deg_s=r.gyro_rms_deg_s,purpose='highest_relaxed'))
for n,a,b in [(41,186,188),(42,112,114),(42,114,116),(42,116,118)]:
    if any(x['flight']==n and x['start_s']==a for x in windows):continue
    r=prior[(prior.flight==n)&(prior.start_s==a)].iloc[0]
    windows.append(dict(flight=n,start_s=a,end_s=b,height_m=r.height_m,strict=bool(r.original_strict),gyro_rms_deg_s=r.gyro_rms_deg_s,purpose='nearby_repeat'))
windows=pd.DataFrame(windows).sort_values(['flight','start_s']).reset_index(drop=True)
windows['window_id']=[f'F{r.flight}_{r.start_s:.0f}' for r in windows.itertuples()]
for i,r in windows.iterrows():
    s=natives[r.flight];s=s[s.t.between(r.start_s,r.end_s,inclusive='left')]
    windows.loc[i,'latitude']=s.latitude.median();windows.loc[i,'longitude']=s.longitude.median();windows.loc[i,'gps_hacc_m']=s.gps_hacc_m.median()
windows.to_csv(DEST/'windows.csv',index=False)

METHODS={
 'ellipsoid38':dict(label='Ellipsoid38',group=[],entry=None,count=0),
 'rawtl37_anchored':dict(label='Full TL37 (source-anchored)',group=[37],entry=models['37_raw_TL_full'],count=16),
 'residual37':dict(label='Ellipsoid38 + TL37',group=[37],entry=models['37_residual_TL_full'],count=16),
 'residual41':dict(label='Ellipsoid38 + TL41',group=[41],entry=models['41_residual_TL_static'],count=8),
 'residual42':dict(label='Ellipsoid38 + TL42',group=[42],entry=models['42_residual_TL_static'],count=8),
 'pooled4142':dict(label='Ellipsoid38 + TL/current41+42',group=[41,42],entry=pooled['41+42_residual_TL_full_current'],count=19),
 'pooled3741':dict(label='Ellipsoid38 + TL/current37+41',group=[37,41],entry=pooled['37+41_residual_TL_full_current'],count=19),
 'pooledall':dict(label='Ellipsoid38 + TL/current37+41+42',group=[37,41,42],entry=pooled['37+41+42_residual_TL_full_current'],count=19)}
rows=[];predictions={};RAW=models['37_raw_TL_full']
anchor=float((np.linalg.norm(D[37]['raw'][D[37]['train']],axis=1)*1000-D[37]['total'][D[37]['train']]).mean())
rawrows=[]
for n,a in D.items():
    for key,m in METHODS.items():
        if key=='rawtl37_anchored':
            e=m['entry'];p=np.linalg.norm(a['raw'],axis=1)*1000-(a['rawfeatures'][:,:16]-np.array(e['reference_feature_mean']))@np.array(e['coefficients'])-anchor
        elif m['entry'] is None:p=a['total']
        else:
            e=m['entry'];p=a['total']-(a['features'][:,:m['count']]-np.array(e['reference_feature_mean']))@np.array(e['coefficients'])
        predictions[(key,n)]=p
    rawpred=np.linalg.norm(a['raw'],axis=1)*1000-(a['rawfeatures'][:,:16]-np.array(RAW['reference_feature_mean']))@np.array(RAW['coefficients'])
    for r in windows[windows.flight==n].itertuples():
        ix=(a['t']>=r.start_s)&(a['t']<r.end_s)
        assert ix.sum()>=39
        for key,m in METHODS.items():
            v=predictions[(key,n)][ix]
            rows.append(dict(window_id=r.window_id,flight=n,start_s=r.start_s,end_s=r.end_s,height_m=r.height_m,strict=r.strict,
                method=key,mean_nt=float(v.mean()),sd_nt=float(v.std(ddof=1)),n=len(v),
                source_flight_used=n in m['group'],training_sample_overlap_fraction=float(a['train'][ix].mean()) if n in m['group'] else 0))
        rawrows.append(dict(window_id=r.window_id,unanchored_raw_TL37_mean_nt=float(rawpred[ix].mean()),
            training_only_anchored_mean_nt=float(rawpred[ix].mean()-anchor),source_anchor_nt=anchor,sd_nt=float(rawpred[ix].std(ddof=1)),
            note='Raw TL has arbitrary DC. The anchored variant borrows only Flight37 training-mean ellipsoid level; it is not an independent absolute calibration.'))
R=pd.DataFrame(rows);R.to_csv(DEST/'all_window_methods.csv',index=False);pd.DataFrame(rawrows).to_csv(DEST/'raw_tl37_dc_gauge.csv',index=False)
# Check the independently reconstructed nominal candidate against the frozen prediction export.
for n in [37,43]:
    saved=pd.read_csv(O/f'pooled_41_42_prediction_flight_{n}.csv')
    assert np.allclose(D[n]['t'],saved.t) and np.allclose(predictions[('pooled4142',n)],saved.pooled_candidate_nt,atol=1e-8,rtol=0)

# Paired block sensitivity of the calibration data. Same static draw and same powered
# source-flight resampling are used across methods so shared uncertainty is retained.
boot=np.load(CAL/'bootstrap_parameters.npz');pars=boot['parameters'];blocks=boot['block_seconds']
rng=np.random.default_rng(41423743);drawmeans={k:[] for k in METHODS}
rawBX37=band(D[37]['rawfeatures'][:,:16]);rawBy37=band(np.linalg.norm(D[37]['raw'],axis=1)*1000)
for draw,(param,seconds) in enumerate(zip(pars,blocks)):
    temp={};sampled={}
    for n,a in D.items():
        vc=(a['raw']-param[:3])@matrix(param).T
        temp[n]=dict(total=np.linalg.norm(vc,axis=1)*1000,X=features(vc,a['I']))
        if n in [37,41,42]:
            tr=a['train'];ix=np.flatnonzero(tr);length=int(seconds*FS)
            starts=np.array([i for i in ix if i+length<=len(tr) and tr[i:i+length].all()])
            assert len(starts)>0
            sampled[n]=np.concatenate([np.arange(s,s+length) for s in rng.choice(starts,int(np.ceil(len(ix)/length)),replace=True)])[:len(ix)]
            temp[n]['BX']=band(temp[n]['X']);temp[n]['By']=band(temp[n]['total'])
    for key,m in METHODS.items():
        if key=='rawtl37_anchored':
            beta=fit(rawBX37[sampled[37]],rawBy37[sampled[37]],RAW['ridge'])
            reference=np.array(RAW['reference_feature_mean'])
            source_anchor=(np.linalg.norm(D[37]['raw'][D[37]['train']],axis=1)*1000-temp[37]['total'][D[37]['train']]).mean()
        elif m['entry'] is not None:
            xx=np.concatenate([temp[n]['BX'][sampled[n],:m['count']] for n in m['group']])
            yy=np.concatenate([temp[n]['By'][sampled[n]] for n in m['group']])
            beta=fit(xx,yy,m['entry']['ridge'])
            reference=np.concatenate([temp[n]['X'][D[n]['train'],:m['count']] for n in m['group']]).mean(0)
        means=[]
        for r in windows.itertuples():
            a=D[r.flight];z=temp[r.flight];ix=(a['t']>=r.start_s)&(a['t']<r.end_s)
            if key=='rawtl37_anchored':
                value=np.linalg.norm(a['raw'][ix],axis=1).mean()*1000-(a['rawfeatures'][ix,:16].mean(0)-reference)@beta-source_anchor
            else:
                value=z['total'][ix].mean()
                if m['entry'] is not None:value-=(z['X'][ix,:m['count']].mean(0)-reference)@beta
            means.append(value)
        drawmeans[key].append(means)
    if (draw+1)%75==0:print(f'Joint sensitivity {draw+1}/{len(pars)}',flush=True)
S=[]
for key,values in drawmeans.items():
    values=np.asarray(values);np.savez_compressed(DEST/f'sensitivity_{key}.npz',means_nt=values,block_seconds=blocks,window_id=windows.window_id.to_numpy(dtype=str))
    for j,r in enumerate(windows.itertuples()):
        intervals=[np.percentile(values[blocks==b,j],[2.5,97.5]) for b in [6,12]]
        S.append(dict(window_id=r.window_id,method=key,conditional_low_nt=float(min(x[0] for x in intervals)),
            conditional_high_nt=float(max(x[1] for x in intervals))))
S=pd.DataFrame(S);R=R.merge(S,on=['window_id','method']);R.to_csv(DEST/'all_window_methods.csv',index=False)

# Geometry-only cross-flight pairs; no method value enters the screen.
near=[]
for x,y in itertools.combinations(windows.itertuples(),2):
    if x.flight==y.flight:continue
    de=(x.longitude-y.longitude)*111319.49*np.cos(np.radians((x.latitude+y.latitude)/2));dn=(x.latitude-y.latitude)*111319.49
    dist=float(np.hypot(de,dn));dh=abs(x.height_m-y.height_m)
    if dist>1 or dh>.25:continue
    for key,m in METHODS.items():
        rx=R[(R.window_id==x.window_id)&(R.method==key)].iloc[0];ry=R[(R.window_id==y.window_id)&(R.method==key)].iloc[0]
        near.append(dict(window_a=x.window_id,window_b=y.window_id,horizontal_m=dist,height_difference_m=dh,
            method=key,difference_b_minus_a_nt=ry.mean_nt-rx.mean_nt,independent_of_powered_training=not(rx.source_flight_used or ry.source_flight_used)))
pd.DataFrame(near).to_csv(DEST/'nearby_cross_flight_differences.csv',index=False)
core=['F37_96','F41_172','F42_124','F42_92','F43_72'];mainmethods=['ellipsoid38','rawtl37_anchored','residual42','pooled4142']
main=R[R.window_id.isin(core)&R.method.isin(mainmethods)].copy();main.to_csv(DEST/'main_comparison.csv',index=False)
main['display']=main.apply(lambda r:f'{r.mean_nt:.0f} ± {r.sd_nt:.0f}'+(' *' if r.source_flight_used else ''),axis=1)
table=main.pivot(index='window_id',columns='method',values='display').reindex(index=core,columns=mainmethods)
table.to_csv(DEST/'main_comparison_display.csv')

plt.rcParams.update({'font.family':'Helvetica','font.size':9,'axes.labelsize':10,'legend.fontsize':8,
    'xtick.direction':'in','ytick.direction':'in','xtick.top':True,'ytick.right':True,'legend.frameon':False,'svg.fonttype':'none'})
colors={'ellipsoid38':'#555555','rawtl37_anchored':'#0072b2','residual42':'#8652a1','pooled4142':'#d55e00'}
for n in [37,41,42,43]:
    q=windows[(windows.flight==n)&(windows.purpose!='nearby_repeat')].sort_values('start_s')
    fig,ax=plt.subplots(figsize=(150/25.4,90/25.4));fig.subplots_adjust(left=.17,right=.97,bottom=.22,top=.96)
    for j,key in enumerate(mainmethods):
        z=R[(R.flight==n)&(R.method==key)].set_index('window_id').loc[q.window_id]
        xx=np.arange(len(q))+(j-1.5)*.12
        ax.errorbar(xx,z.mean_nt,yerr=z.sd_nt,fmt=['o','s','^','D'][j],ms=4,c=colors[key],capsize=3,lw=.8,label=METHODS[key]['label'])
    ax.set_xticks(np.arange(len(q)),[f'{r.start_s:.0f}–{r.end_s:.0f}s\n{r.height_m:.2f}m' for r in q.itertuples()])
    ax.set(xlabel=f'Flight {n} recording interval andmedian height',ylabel='Conditional corrected field (nT)')
    ax.ticklabel_format(axis='y',style='plain',useOffset=False);ax.legend(loc='best',fontsize=7)
    for ext in ['png','svg']:fig.savefig(DEST/f'flight_{n}_method_agreement.{ext}',dpi=220)
    plt.close(fig)
# Calibration sensitivity is kept distinct from short-term SD, on its actual scale.
fig,ax=plt.subplots(figsize=(150/25.4,90/25.4));fig.subplots_adjust(left=.36,right=.97,bottom=.19,top=.96)
for j,key in enumerate(mainmethods):
    r=R[(R.window_id=='F43_72')&(R.method==key)].iloc[0]
    ax.plot([r.conditional_low_nt,r.conditional_high_nt],[j,j],c=colors[key],lw=1.1)
    ax.plot([r.mean_nt-r.sd_nt,r.mean_nt+r.sd_nt],[j,j],c=colors[key],lw=5)
    ax.plot(r.mean_nt,j,'o',c=colors[key],ms=4)
ax.set_yticks(range(4),[METHODS[k]['label'] for k in mainmethods]);ax.invert_yaxis()
ax.set(xlabel='Flight43,72–74s corrected field (nT)',ylim=(3.6,-.6))
ax.ticklabel_format(axis='x',style='plain',useOffset=False)
for ext in ['png','svg']:fig.savefig(DEST/f'flight43_scatter_vs_calibration_sensitivity.{ext}',dpi=220)
plt.close(fig)

# Explicitly retain unsuccessful and differently gauged model outputs; no consensus averaging.
summary=dict(window_selection='Existing height/motion choices, highest3perflight; add previously identified nearby repeats. No magnetic reselection.',
    methods={k:{'label':m['label'],'powered_source_flights':m['group']} for k,m in METHODS.items()},
    processing='Same40Hz interpolation,8Hz lowpass,20Hz analysis andsame time masks for all methods. Each value is mean±sampleSD, not mean uncertainty.',
    joint_sensitivity='300paired draws:Flight38 static-calibration block-bootstrap parameters plus independent6s/12s powered-source block resamples,refitting residual coefficients with frozen model/ridge. Same draw used across methods. Source-only gauge reference is recomputed over original training windows. Envelope of2.5–97.5percentiles for6s and12s blocks.',
    limitations=['Model andridge selection held fixed; no overall-gain uncertainty, environmental truth,spatial-gradient discrepancy or total systematic uncertainty.',
        'Source-flight overlap is flagged; agreeing predictions on a source flight are not independent validation.',
        'All residual methods share the Flight38 baseline. Their agreement cannot establish independent absolute accuracy.',
        'Raw TL37 unanchored means have arbitraryDC; exported separately. A source-only anchored variant borrows the same baseline andis not independent field truth.',
        'Nearby matching uses≤1m horizontal and≤0.25mheight, but metre-class GPS andunmeasured sensor lever arm preclude confirmedcoincidence.',
        'Training group choice was retrospective; a fresh test andindependentfield reference are stillneeded.'],
    static_gain_convention=static['scale_convention'],
    source_sha256={str(p):hashlib.sha256(p.read_bytes()).hexdigest() for p in list(SOURCES.values())+[O/'models.json',O/'pooled_models.json',CAL/'model.json',CAL/'bootstrap_parameters.npz']})
(DEST/'summary.json').write_text(json.dumps(summary,indent=2))
print(table.to_string(),flush=True)
print('Highest43 sensitivity:',R[(R.window_id=='F43_72')&R.method.isin(mainmethods)][['method','mean_nt','sd_nt','conditional_low_nt','conditional_high_nt']].to_string(index=False),flush=True)
print('Nearby geometry pairs:',len(near)//len(METHODS),flush=True)
assert len(windows)==15 and len(R)==15*8 and all(len(a)==300 for a in drawmeans.values())
assert not windows.duplicated(['flight','start_s']).any()
print('PASS:15fixedwindows,8frozenmethods,matched nominalprediction reconstruction,300jointdraws,no field-basedselection.',flush=True)
