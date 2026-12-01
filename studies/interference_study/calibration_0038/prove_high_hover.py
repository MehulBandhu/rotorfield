"""Audit and visualize the high-hover corrected field estimate, not absolute accuracy."""
import json,hashlib
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.ticker import ScalarFormatter,MultipleLocator
from analyze import ROOT,OUT,apply


def plain(axis):
    f=ScalarFormatter(useOffset=False);f.set_scientific(False);axis.set_major_formatter(f)


def main():
    dest=OUT/'high_hover_evidence';dest.mkdir(exist_ok=True)
    source=OUT/'flight_37_disjoint_pairs.csv';d=pd.read_csv(source)
    q=pd.read_csv(OUT/'quiet_totals.csv');q=q[(q.flight==37)&(q.height_m>=3.4)]
    assert q.start_s.tolist()==[88,94,96]
    model=json.loads((OUT/'models.json').read_text())['ellipsoid'];w=np.array(model['parameters'])
    d['corrected_nt']=apply(d[['bx_ut','by_ut','bz_ut']].to_numpy(),w,'ellipsoid')*1000
    mask=np.zeros(len(d),bool)
    for r in q.itertuples():mask|=d.t.between(r.start_s,r.end_s,inclusive='left').to_numpy()
    chosen=d.loc[mask].copy();b=chosen.corrected_nt.to_numpy();mean=b.mean()
    weighted=np.average(q.corrected_mean_ut*1000,weights=q.samples)
    assert len(chosen)==q.samples.sum()==256 and np.isclose(mean,weighted)
    h=pd.read_csv(OUT/'flight_37_valid_height.csv')
    chosen=pd.merge_asof(chosen.sort_values('t'),h[['t','height_m']].dropna().sort_values('t'),on='t',direction='nearest',tolerance=.04)
    assert chosen.height_m.notna().all()
    chosen[['t','bx_ut','by_ut','bz_ut','corrected_nt','height_m']].to_csv(dest/'all_256_samples.csv',index=False)
    fold_values=[]
    for f in json.loads((OUT/'fold_parameters.json').read_text()):
        if f['model']=='ellipsoid':fold_values.append({'omitted_block':f['fold'],'pooled_mean_nt':float(apply(chosen[['bx_ut','by_ut','bz_ut']].to_numpy(),np.array(f['parameters']),'ellipsoid').mean()*1000)})
    pd.DataFrame(fold_values).to_csv(dest/'calibration_subset_means.csv',index=False)
    summary={'estimate_nt':mean,'estimate_ut':mean/1000,'samples':len(b),'pooled_sample_sd_nt':float(b.std(ddof=1)),
             'samples_p05_p95_nt':np.quantile(b,[.05,.95]).tolist(),'weighted_mean_check_nt':float(weighted),
             'calibration_subset_range_nt':[min(f['pooled_mean_nt'] for f in fold_values),max(f['pooled_mean_nt'] for f in fold_values)],
             'calibration_held_out_from_flight37':True,'absolute_field_reference':None,
             'transformation':'1000 * norm(L @ (raw_gain_vector_uT - b_uT)); L and b fitted only on Flight38',
             'offset_ut':w[:3].tolist(),'transform':model['matrix'],'gain_convention':'det(L)=1, raw nominal gain scale retained; absolute gain not calibrated',
             'input_hashes':{str(p.relative_to(ROOT)):hashlib.sha256(p.read_bytes()).hexdigest() for p in [source,OUT/'models.json',OUT/'quiet_totals.csv',OUT/'fold_parameters.json']}}
    (dest/'arithmetic_and_limits.json').write_text(json.dumps(summary,indent=2))
    fig,ax=plt.subplots(2,2,figsize=(14,9),layout='constrained',gridspec_kw={'width_ratios':[1.5,1]})
    period=d[d.t.between(84,100)];hp=h[h.t.between(84,100)]
    ax[0,0].plot(hp.t,hp.height_m,color='#a87535',lw=1)
    ax[0,0].set(xlim=(84,100),ylabel='Valid lidar range (m)',xlabel='Recording time (s)',title='Highest stable hover: roughly 3.4 m')
    ax[1,0].plot(period.t,period.corrected_nt,color='#2f709b',lw=.6,alpha=.65)
    ax[1,0].scatter(chosen.t,b,s=10,color='#174f78',label='256 selected samples')
    ax[1,0].axhline(mean,color='#a34c29',ls='--',label=f'Pooled mean: {mean:,.1f} nT')
    for r in q.itertuples():
        for a in ax[:,0]:a.axvspan(r.start_s,r.end_s,color='#82b88f',alpha=.2)
        ax[1,0].plot([r.start_s,r.end_s],[r.corrected_mean_ut*1000]*2,color='#264d35',lw=2)
    ax[1,0].set(xlim=(84,100),ylabel='Corrected total field (nT)',xlabel='Recording time (s)',title='Corrected samples: three quiet windows, no extra smoothing')
    ax[1,0].legend(fontsize=9);plain(ax[1,0].yaxis)
    bins=np.arange(np.floor(b.min()/10)*10,np.ceil(b.max()/10)*10+10.1,10)
    ax[0,1].hist(b,bins=bins,color='#4a85a9',edgecolor='white')
    ax[0,1].axvline(mean,color='#a34c29',ls='--',label=f'Mean {mean:,.1f} nT')
    ax[0,1].set(xlabel='Corrected total field (nT)',ylabel='Sample count',title=f'All 256 selected samples; SD {b.std(ddof=1):.1f} nT')
    plain(ax[0,1].xaxis);ax[0,1].xaxis.set_major_locator(MultipleLocator(50));ax[0,1].legend(fontsize=9)
    labels=['Full calibration']+[f'Omit block {f["omitted_block"]+1}' for f in fold_values]
    vals=[mean]+[f['pooled_mean_nt'] for f in fold_values]
    ax[1,1].scatter(vals,np.arange(6),s=45,color=['#174f78']+['#bd843a']*5)
    ax[1,1].axvline(mean,color='#174f78',ls='--',alpha=.7)
    ax[1,1].set(yticks=np.arange(6),yticklabels=labels,xlabel='Same 256 samples: recalculated mean (nT)',title='Calibration sensitivity — not an accuracy interval')
    plain(ax[1,1].xaxis);ax[1,1].invert_yaxis()
    for a in ax.flat:a.grid(alpha=.2)
    fig.suptitle('Evidence for the highest-hover estimate: about 41,200 nT (41.2 µT)',fontsize=16)
    fig.supxlabel('This verifies the corrected-data calculation. Absolute magnetic accuracy is unproven; no clean field reference exists.',fontsize=10)
    fig.savefig(dest/'high_hover_field_evidence.png',dpi=170);plt.close(fig)
    print(json.dumps(summary,indent=2));print(q[['start_s','end_s','height_m','samples','corrected_mean_ut','corrected_sd_ut']].to_string(index=False))

if __name__=='__main__':main()
