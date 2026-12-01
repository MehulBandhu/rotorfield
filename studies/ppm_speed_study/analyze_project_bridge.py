from pathlib import Path
import sys
sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from source_integrity import matches_frozen_source
from pathlib import Path
import json,hashlib,math
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
P=Path(__file__).resolve().parent;R=P/'project_filter_bridge'

def inclusive(g):return np.where(g.outbound_arrived & g.outbound_miss_m.notna(),g.outbound_miss_m,np.inf)
def nr(v,p):return float(np.sort(v)[min(len(v)-1,math.ceil(p*len(v))-1)])
def run():
    old=pd.concat([pd.read_csv(f) for f in sorted((P/'ground_velocity_study/results').glob('site_*.csv'))],ignore_index=True)
    old=old[old.cohort.eq('original') & old.length_km.eq(5)&old.aiding.isin(['air','ground_body'])&old['mode'].eq('magnetic')].copy();assert len(old)==400
    new=pd.concat([pd.read_csv(f) for f in sorted((R/'results').glob('mission_*_n6000.csv'))],ignore_index=True);assert len(new)==400
    high=pd.concat([pd.read_csv(f) for f in sorted((R/'results').glob('mission_*_n20000.csv'))],ignore_index=True);assert len(high)==80
    for df in [old,new,high]:assert not df.duplicated(['mission','aiding','case']).any()
    manifest=pd.read_csv(P/'realistic_navigation/results/route_manifest.csv').set_index('route')
    for df,label in [(old,'Current filter, 4096'),(new,'Project filter, 6000'),(high,'Project filter, 20000 checks')]:
        df['estimator']=label;df['cluster']=[manifest.loc[20+int(mid)%100,'cluster'] for mid in df.mission]
    allm=pd.concat([old,new,high]);allm.to_csv(R/'all_runs.csv',index=False)
    rows=[];rng=np.random.default_rng(20261128)
    for (est,aid,head),g in allm.groupby(['estimator','aiding','case']):
        v=inclusive(g);blocks=[inclusive(b) for _,b in g.groupby('cluster')];boot=[]
        for _ in range(2000):
            b=np.concatenate([blocks[k] for k in rng.integers(0,len(blocks),len(blocks))]);boot.append(float(np.median(b)))
        rows.append(dict(estimator=est,aiding=aid,case=head,n=len(g),arrivals=int(g.outbound_arrived.sum()),median_m=float(np.median(v)),p95_m=nr(v,.95),within30=float(np.mean(v<=30)),within100=float(np.mean(v<=100)),coverage=float(g.coverage.mean()),used_median=float(g.used.median()),median_ci_low=nr(boot,.025),median_ci_high=nr(boot,.975)))
    summary=pd.DataFrame(rows);summary.to_csv(R/'summary.csv',index=False)
    paired=old.merge(new,on=['mission','aiding','case'],suffixes=('_current','_project'),validate='one_to_one');assert len(paired)==400
    paired['change_m']=paired.outbound_miss_m_project-paired.outbound_miss_m_current;paired.to_csv(R/'paired_changes.csv',index=False)
    conv=new.merge(high,on=['mission','aiding','case'],suffixes=('_6000','_20000'),validate='one_to_one');assert len(conv)==80
    cr=[]
    for (aid,head),g in conv.groupby(['aiding','case']):
        a=np.where(g.outbound_arrived_6000,g.outbound_miss_m_6000,np.inf);b=np.where(g.outbound_arrived_20000,g.outbound_miss_m_20000,np.inf);both=np.isfinite(a)&np.isfinite(b)
        cr.append(dict(aiding=aid,case=head,n=len(g),median_6000=float(np.median(a)),median_20000=float(np.median(b)),median_abs_change=float(np.median(abs(a[both]-b[both]))),max_abs_change=float(np.max(abs(a[both]-b[both]))),arrivals_6000=int(g.outbound_arrived_6000.sum()),arrivals_20000=int(g.outbound_arrived_20000.sum())))
    pd.DataFrame(cr).to_csv(R/'convergence.csv',index=False);conv.to_csv(R/'paired_convergence.csv',index=False)
    plt.rcParams.update({'font.size':10,'axes.spines.top':False,'axes.spines.right':False,'figure.dpi':160})
    fig,axs=plt.subplots(2,2,figsize=(10,7),sharex=True,sharey=True)
    for ax,(aid,head) in zip(axs.ravel(),[(a,h) for a in ['air','ground_body'] for h in ['Lite buffer','Toroid 1 Hz buffer']]):
        for df,label,col in [(old,'Current filter','#8b9299'),(new,'Project filter','#007d86')]:
            g=df[df.aiding.eq(aid)&df.case.eq(head)];v=np.sort(inclusive(g));ok=np.isfinite(v);ax.step(v[ok],np.arange(1,len(v)+1)[ok]/len(v)*100,where='post',label=label,color=col,lw=2)
        ax.axvline(30,color='#c69833',ls=':',lw=1);ax.set_title(('Airspeed + wind' if aid=='air' else 'Body ground velocity')+' | '+('Lite' if head.startswith('Lite') else 'Toroid 1 Hz'));ax.grid(alpha=.15);ax.set_xlim(0,500);ax.set_ylim(0,100)
    axs[0,0].legend(frameon=False);fig.supxlabel('True distance from B at arrival declaration (m)');fig.supylabel('All missions within this distance (%)');fig.tight_layout();fig.savefig(R/'figures/endpoint_cdf.png');plt.close(fig)
    fig,axs=plt.subplots(1,2,figsize=(10,4))
    for ax,aid in zip(axs,['air','ground_body']):
        for head,col,mark in [('Lite buffer','#007d86','o'),('Toroid 1 Hz buffer','#a46a30','s')]:
            g=conv[conv.aiding.eq(aid)&conv.case.eq(head)];ax.scatter(g.outbound_miss_m_6000,g.outbound_miss_m_20000,label=head.replace(' buffer',''),c=col,marker=mark,s=30,alpha=.7)
        m=max(ax.get_xlim()[1],ax.get_ylim()[1]);ax.plot([0,m],[0,m],':',c='grey');ax.set_xlim(0,m);ax.set_ylim(0,m);ax.set_title('Airspeed + wind' if aid=='air' else 'Body ground velocity');ax.set_xlabel('6,000 particles: B miss (m)');ax.set_ylabel('20,000 particles: B miss (m)');ax.grid(alpha=.15)
    axs[0].legend(frameon=False);fig.tight_layout();fig.savefig(R/'figures/convergence.png');plt.close(fig)
    plan=json.loads((R/'PLAN.json').read_text())
    for path,digest in plan['source_sha256'].items():assert matches_frozen_source(Path(path), digest),path
    checks=json.loads((R/'checks.json').read_text());assert all(checks.values())
    verification=dict(main_runs=400,high_particle_runs=80,existing_comparison_runs=400,matched_missions=100,higher_count_matched_missions=20,all_sources_unchanged=True,all_rows_unique=True,status_counts=allm.groupby(['estimator','status']).size().to_dict())
    verification['status_counts']={str(k):int(v) for k,v in verification['status_counts'].items()};(R/'verification.json').write_text(json.dumps(verification,indent=2))
    print(summary.to_string(index=False));print(pd.DataFrame(cr).to_string(index=False))
if __name__=='__main__':run()
