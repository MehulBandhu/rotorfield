"""Retrospective pooled extension, chosen after observing single-flight transfer limits."""
from pathlib import Path
import runpy,json,itertools
import numpy as np
import pandas as pd
ROOT=Path(__file__).resolve().parent
N=runpy.run_path(str(ROOT/'analyze_airborne_tl.py'))
DATA=N['DATA'];MODELS=N['MODELS'];fit=N['fit'];getx=N['getx'];gety=N['gety'];diagnose=N['diagnose'];evaluation=N['evaluation']
OUT=ROOT/'results';scores=[];metrics=[];models={};selected={};diags=[]
for size in [2,3]:
    for group in itertools.combinations([37,41,42],size):
        key='+'.join(map(str,group))
        null_sse=sum(float(np.sum(DATA[n]['BFcal'][DATA[n]['train']]**2)) for n in group)
        count=sum(int(DATA[n]['train'].sum()) for n in group);null=np.sqrt(null_sse/count)
        local={}
        for model in MODELS:
            xx=np.concatenate([getx(DATA[n],model,True)[DATA[n]['train']] for n in group])
            yy=np.concatenate([gety(DATA[n],model,True)[DATA[n]['train']] for n in group])
            diag=diagnose(xx);diags.append(dict(train_group=key,model=model,**diag))
            trials=[]
            for lam in N['RIDGES']:
                sse=0.;total=0
                for held in group:
                    train=[n for n in group if n!=held]
                    x=np.concatenate([getx(DATA[n],model,True)[DATA[n]['train']] for n in train])
                    y=np.concatenate([gety(DATA[n],model,True)[DATA[n]['train']] for n in train])
                    b,_=fit(x,y,lam);a=DATA[held];test=a['train'];e=gety(a,model,True)[test]-getx(a,model,True)[test]@b
                    sse+=float(e@e);total+=len(e)
                trials.append((np.sqrt(sse/total),lam))
            cv,lam=min(trials);beta,_=fit(xx,yy,lam)
            reference=np.concatenate([getx(DATA[n],model)[DATA[n]['train']] for n in group]).mean(0)
            local[model]=cv
            entry=dict(train_group=key,model=model,ridge=lam,cv_band_rmse_nt=float(cv),null_ellipsoid_cv_band_rmse_nt=float(null),
                improvement_vs_ellipsoid_cv_pct=float(100*(1-cv/null)),coefficients=beta.tolist(),reference_feature_mean=reference.tolist())
            scores.append({k:v for k,v in entry.items() if k not in ['coefficients','reference_feature_mean']});models[f'{key}_{model}']=entry
            for target in [37,41,42,43]:
                if target in group:continue
                a=DATA[target];pred=gety(a,model)-(getx(a,model)-reference)@beta;mask=a['test']
                metrics.append(dict(train_group=key,test_flight=target,model=model,**evaluation(a,pred,mask)))
        eligible={k:v for k,v in local.items() if k.startswith('residual_') and v<=.9*null}
        selected[key]=min(eligible,key=eligible.get) if eligible else 'ellipsoid_baseline'
        print('Pooled',key,'training-only selection:',selected[key],flush=True)
pd.DataFrame(scores).to_csv(OUT/'pooled_training_cv.csv',index=False)
pd.DataFrame(metrics).to_csv(OUT/'pooled_cross_flight_metrics.csv',index=False)
(OUT/'pooled_models.json').write_text(json.dumps(models,indent=2))
(OUT/'pooled_identifiability.json').write_text(json.dumps(diags,indent=2))
(OUT/'pooled_selected_models.json').write_text(json.dumps(selected,indent=2))
# Resample6s blocks within each source flight, never across a flight or a gap.
rng=np.random.default_rng(414237);bootrows=[];coefrows=[]
for groupkey,model in selected.items():
    if model=='ellipsoid_baseline':continue
    group=list(map(int,groupkey.split('+')));entry=models[f'{groupkey}_{model}'];draws=[]
    if groupkey=='41+42':
        np.savez_compressed(OUT/'pooled_41_42_training_design.npz',
            band_features=np.concatenate([getx(DATA[n],model,True)[DATA[n]['train']] for n in group]),
            band_target=np.concatenate([gety(DATA[n],model,True)[DATA[n]['train']] for n in group]),
            full_features=np.concatenate([getx(DATA[n],model)[DATA[n]['train']] for n in group]),
            source_flight=np.concatenate([np.full(DATA[n]['train'].sum(),n) for n in group]))
    for _ in range(80):
        xs=[];ys=[]
        for n in group:
            a=DATA[n];tr=a['train'];idx=np.flatnonzero(tr)
            starts=np.array([i for i in idx if i+120<=len(tr) and tr[i:i+120].all()])
            ix=np.concatenate([np.arange(i,i+120) for i in rng.choice(starts,int(np.ceil(len(idx)/120)),replace=True)])[:len(idx)]
            xs.append(getx(a,model,True)[ix]);ys.append(gety(a,model,True)[ix])
        beta,_=fit(np.concatenate(xs),np.concatenate(ys),entry['ridge']);draws.append(beta)
    draws=np.asarray(draws);np.savez(OUT/f'pooled_bootstrap_{groupkey.replace("+","_")}.npz',coefficients=draws)
    for i,name in enumerate(N['BASE_NAMES'][:len(draws[0])]):
        coefrows.append(dict(train_group=groupkey,model=model,feature=name,coefficient=entry['coefficients'][i],
            conditional_low=float(np.percentile(draws[:,i],2.5)),conditional_high=float(np.percentile(draws[:,i],97.5))))
    for target in [37,41,42,43]:
        if target in group:continue
        a=DATA[target];mask=a['test'];x=getx(a,model)[mask]-np.array(entry['reference_feature_mean'])
        predictions=gety(a,model)[mask,None]-x@draws.T
        sds=predictions.std(0,ddof=1);means=predictions.mean(0)
        bootrows.append(dict(train_group=groupkey,test_flight=target,model=model,
            conditional_sd_low_nt=float(np.percentile(sds,2.5)),conditional_sd_high_nt=float(np.percentile(sds,97.5)),
            conditional_mean_low_nt=float(np.percentile(means,2.5)),conditional_mean_high_nt=float(np.percentile(means,97.5))))
        if groupkey=='41+42':
            pred=gety(a,model)-(getx(a,model)-np.array(entry['reference_feature_mean']))@np.array(entry['coefficients'])
            export=pd.DataFrame(dict(t=a['t'],height_m=a['h'],current_a=a['I'],evaluation_mask=mask,
                frozen_ellipsoid_nt=a['cal'],pooled_candidate_nt=pred))
            export.to_csv(OUT/f'pooled_41_42_prediction_flight_{target}.csv',index=False)
            np.savez_compressed(OUT/f'pooled_41_42_features_flight_{target}.npz',features=getx(a,model))
            fig,ax=N['plt'].subplots(figsize=(150/25.4,90/25.4));fig.subplots_adjust(left=.18,right=.97,bottom=.19,top=.96)
            ax.plot(a['t'],np.where(mask,a['cal'],np.nan),color='#999999',lw=.8,label='Fixed ellipsoid baseline')
            ax.plot(a['t'],np.where(mask,pred,np.nan),color='#d55e00',lw=.8,label='TL + current residual, trained on41+42')
            ax.set(xlabel=f'Flight {target} recording time (s)',ylabel='Conditional corrected total (nT)')
            ax.ticklabel_format(axis='y',style='plain',useOffset=False);ax.legend(loc='best')
            fig.savefig(ROOT/f'figures/pooled_41_42_test_{target}.png',dpi=200);N['plt'].close(fig)
pd.DataFrame(bootrows).to_csv(OUT/'pooled_bootstrap_transfer.csv',index=False)
pd.DataFrame(coefrows).to_csv(OUT/'pooled_selected_coefficients.csv',index=False)
(ROOT/'POOLED_EXTENSION.json').write_text(json.dumps(dict(
    status='Post-single-flight exploratory extension; motivated by single-flight extrapolation failures. Not prospectively preregistered or blind.',
    groups=['37+41','37+42','41+42','37+41+42'],
    selection='Leave-one-training-flight-out CV chooses ridge and residual model using only source-group eligible samples. Other flights excluded from all fits and selection.',
    absolute_reference='None. All results are descriptive variation, not true-field error.'),indent=2))
print(pd.DataFrame(scores).to_string(index=False))
print('POOLED HELDOUT RESULTS:')
print(pd.DataFrame(metrics)[['train_group','test_flight','model','sd_nt','ellipsoid_sd_nt','band_rms_nt','ellipsoid_band_rms_nt','mean_shift_from_ellipsoid_nt']].to_string(index=False))
assert len(scores)==24 and len(metrics)==42
print('PASS:source-group CV andreference-only pooling; no target-flight fit or centering.')
