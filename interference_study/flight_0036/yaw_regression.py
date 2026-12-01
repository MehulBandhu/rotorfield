"""Full-band X/Y versus yaw, Flight 36 only; fit and transfer residuals."""
from pathlib import Path
import json
import hashlib
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

ROOT=Path(__file__).resolve().parent
OUT=ROOT/'results/yaw_regression'
INTERVALS=[(80,132),(192,234)]


def design(yaw):
    return np.column_stack([np.ones(len(yaw)),np.cos(yaw),np.sin(yaw)])


def fit(yaw,field):
    x=design(yaw)
    coef,_,rank,s=np.linalg.lstsq(x,field,rcond=None)
    assert rank==3
    return coef,float(s[0]/s[-1])


def stats(actual,predicted):
    error=(actual-predicted)*1000
    return {'rmse_nt':np.sqrt(np.mean(error**2,axis=0)).tolist(),
            'residual_std_nt':np.std(error,axis=0).tolist(),
            'residual_mean_nt':error.mean(axis=0).tolist(),
            'raw_std_nt':(actual.std(axis=0)*1000).tolist(),
            'r_squared':(1-np.sum(error**2,axis=0)/np.sum(((actual-actual.mean(axis=0))*1000)**2,axis=0)).tolist()}


def main():
    OUT.mkdir(exist_ok=True)
    source=ROOT/'results/nonoverlapping_pairs.csv'
    d=pd.read_csv(source).dropna(subset=['yaw','bx_ut','by_ut']).copy()
    yaw=d.yaw.to_numpy();field=d[['bx_ut','by_ut']].to_numpy();x=design(yaw)
    masks=[d.t.between(a,b,inclusive='left').to_numpy() for a,b in INTERVALS]
    active=masks[0]|masks[1]
    pooled,condition=fit(yaw[active],field[active])
    own=np.full_like(field,np.nan);transfer=np.full_like(field,np.nan)
    pooled_pred=np.full_like(field,np.nan);pooled_pred[active]=x[active]@pooled
    report={'model':'Baxis = a + b*cos(yaw) + c*sin(yaw); each axis fitted independently',
            'axes':['X','Y'],'coefficient_rows':['a_ut','b_ut','c_ut'],
            'source_sha256':hashlib.sha256(source.read_bytes()).hexdigest(),
            'intervals_s':INTERVALS,'filter':'none added; native disjoint SET/RESET pairs',
            'pooled_coefficients':pooled.tolist(),'pooled_design_condition':condition,
            'pooled_in_sample':stats(field[active],pooled_pred[active]),'runs':[],
            'limitations':['Full-band residuals include roll/pitch, spatial field, calibration error and interference',
                           'Limited yaw range; coefficients are not a full compass calibration',
                           'Separate-run fit can absorb a run-specific offset; residuals are in-sample',
                           'Cross-run residuals are held out; source rows remain temporally correlated']}
    coefficients=[]
    for k,mask in enumerate(masks):
        coef,cond=fit(yaw[mask],field[mask]);coefficients.append(coef)
        own[mask]=x[mask]@coef
        test=masks[1-k];transfer[test]=x[test]@coef
        report['runs'].append({'run':k+1,'samples':int(mask.sum()),
            'yaw_min_deg':float(np.degrees(yaw[mask].min())),
            'yaw_max_deg':float(np.degrees(yaw[mask].max())),
            'coefficients':coef.tolist(),'design_condition':cond,
            'own_fit':stats(field[mask],own[mask]),
            'pooled_fit':stats(field[mask],pooled_pred[mask]),
            'predict_other_run':stats(field[test],transfer[test])})
    report['separate_run_in_sample']=stats(field[active],own[active])
    report['cross_run_held_out']=stats(field[active],transfer[active])
    export=d[['t','yaw','bx_ut','by_ut']].copy();export['yaw_deg']=np.degrees(yaw)
    export['fit_run']=np.select(masks,[1,2],default=0)
    for j,axis in enumerate('xy'):
        for name,pred in [('own_run',own),('pooled',pooled_pred),('other_run',transfer)]:
            export[f'b{axis}_{name}_predicted_ut']=pred[:,j]
            export[f'b{axis}_{name}_residual_nt']=(field[:,j]-pred[:,j])*1000
    export.to_csv(OUT/'residuals.csv',index=False)
    (OUT/'results.json').write_text(json.dumps(report,indent=2))
    fig,ax=plt.subplots(4,2,figsize=(13,11),sharex='col',layout='constrained')
    for k,mask in enumerate(masks):
        t=d.t.to_numpy()[mask]
        for j,axis in enumerate('XY'):
            ax[j,k].plot(t,field[mask,j],color='#255e8a',lw=.65,label='Measured')
            ax[j,k].plot(t,own[mask,j],color='#d27830',lw=1,label='Yaw fit')
            ax[j,k].set_ylabel(f'B{axis} (µT)')
            err=(field[mask,j]-own[mask,j])*1000
            ax[j+2,k].plot(t,err,color='#395f5a',lw=.65)
            ax[j+2,k].axhline(0,color='black',lw=.5)
            ax[j+2,k].set_ylabel(f'{axis} residual (nT)')
        ax[0,k].set_title(f'Hover {k+1}: {INTERVALS[k][0]}–{INTERVALS[k][1]} s')
        ax[3,k].set_xlabel('Time from recording start (s)')
    for row in range(4):
        ymin=min(ax[row,0].get_ylim()[0],ax[row,1].get_ylim()[0]);ymax=max(ax[row,0].get_ylim()[1],ax[row,1].get_ylim()[1])
        for k in range(2):ax[row,k].set_ylim(ymin,ymax)
    for a in ax.flat:a.grid(alpha=.2)
    ax[0,0].legend(ncol=2)
    fig.suptitle('Flight 36 — X/Y regressed on yaw; separate fit for each hover',fontsize=15)
    fig.supxlabel('Full-band, in-sample residual = measured − (a + b cos yaw + c sin yaw); no added smoothing.',fontsize=10)
    fig.savefig(OUT/'yaw_fit_and_residuals.png',dpi=155);plt.close(fig)
    fig,ax=plt.subplots(1,2,figsize=(12,5),layout='constrained')
    for j,axis in enumerate('XY'):
        for k,mask in enumerate(masks):
            color=['#255e8a','#d27830'][k]
            ax[j].scatter(np.degrees(yaw[mask]),field[mask,j],s=3,alpha=.16,color=color)
            support=np.linspace(yaw[mask].min(),yaw[mask].max(),300)
            ax[j].plot(np.degrees(support),(design(support)@coefficients[k])[:,j],color=color,label=f'Hover {k+1} fit')
        support=np.linspace(yaw[active].min(),yaw[active].max(),300)
        ax[j].plot(np.degrees(support),(design(support)@pooled)[:,j],color='black',ls='--',label='Pooled fit')
        ax[j].set(xlabel='Logged yaw (degrees)',ylabel=f'B{axis} (µT)',title=f'{axis} component versus yaw');ax[j].legend();ax[j].grid(alpha=.2)
    fig.savefig(OUT/'components_vs_yaw.png',dpi=155);plt.close(fig)
    # Synthetic regression recovery guards coefficient order and residual sign.
    testyaw=np.linspace(-1,1,100);truth=np.array([[4.,-2.],[7.,3.],[-5.,8.]])
    recovered,_=fit(testyaw,design(testyaw)@truth)
    assert np.allclose(truth,recovered)
    assert np.isfinite(export.loc[active,'bx_own_run_residual_nt']).all()
    print(json.dumps(report,indent=2))


if __name__=='__main__':main()
