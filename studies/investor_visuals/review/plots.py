"""Regenerate text-free plots directly from the review CSVs."""
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.colors import LinearSegmentedColormap
from matplotlib.tri import Triangulation
from maps import ROOT, OUT, COLORS

BG, ICE, WARM, PALE, LINE = '#070d21','#65eff0','#ffaf80','#f2f5fb','#233556'
DATA=ROOT/'docs/evidence'

def sheet(w,h):
    fig=plt.figure(figsize=(w,h),dpi=180,facecolor=BG)
    return fig

def write(fig,name):
    fig.savefig(OUT/f'rf-{name}.png',facecolor=BG)
    plt.close(fig)

def drift():
    a=pd.read_csv(DATA/'inertial-windows.csv')
    a=a.pivot(index=['flight','segment','start_fc_s'],columns='horizon_s',values='error_vs_gps_m')
    assert a.count().tolist()==[79,78,76,73,67,61,43]
    assert a[60].dropna().index.get_level_values('flight').nunique()==6
    assert a.max().max()<700
    times=a.columns.values
    fig=sheet(10,3.4)
    ax=fig.add_axes((.055,.10,.89,.8))
    for t in range(0,61,10):
        ax.axvline(t,color=LINE,lw=.65)
    for v in range(0,701,100):
        ax.axhline(v,color=LINE,lw=.65)
    ax.plot(times,a.to_numpy().T,c='#799dea',alpha=.30,lw=.83)
    ax.plot(times,a.median(),c=ICE,lw=2.4,marker='o',mfc=BG,mec=ICE,mew=1.5,ms=6)
    ax.set(xlim=(-1,61),ylim=(-25,700))
    ax.axis('off')
    write(fig,'drift')

def terrace():
    a=pd.read_csv(DATA/'terrace-grid.csv')
    assert len(a)==56 and not a.duplicated(['x_m','y_m']).any()
    keep=a.snr>=3
    good=keep & (a.ok==1)
    assert (good.sum(),(keep&~good).sum(),(~keep).sum())==(33,16,7)
    cmap=LinearSegmentedColormap.from_list('field',COLORS/255)
    fig=sheet(10,4.35)
    for i,mask in enumerate([keep,good]):
        ax=fig.add_axes((.036+.49*i,.06,.438,.88))
        d=a[mask]
        grid=Triangulation(d.x_m,d.y_m)
        ax.tricontourf(grid,d.field_nT,levels=np.linspace(38800,41800,301),cmap=cmap,extend='both')
        ax.tricontour(grid,d.field_nT,levels=np.arange(38800,41801,250),colors=PALE,linewidths=.5,alpha=.45)
        for v in range(8):
            ax.plot([v,v],[0,6],color=PALE,alpha=.17,lw=.6)
        for v in range(7):
            ax.plot([0,7],[v,v],color=PALE,alpha=.17,lw=.6)
        for sub,shape,fc,ec in [(good,'o',PALE,BG),(keep&~good,'o',BG,PALE),(~keep,'x','#8eacda',None)]:
            ax.scatter(a.x_m[sub],a.y_m[sub],marker=shape,s=29,c=fc,edgecolors=ec,linewidth=1.3,zorder=5)
        ax.set_aspect('equal')
        ax.set(xlim=(-.25,7.25),ylim=(-.25,6.25))
        ax.axis('off')
    write(fig,'terrace')

def replay():
    a=pd.read_csv(DATA/'gsi-plan-pairs.csv')
    ref=pd.read_csv(DATA/'gsi-plan-comparison.csv')
    p=a.pivot(index=['radius_m','scenario','trial'],columns='method',values='median_error_m')
    assert p.shape==(240,4) and not p.isna().any().any()
    assert np.isposinf(p['Current INS + magnetics']).sum()==7
    assert np.isfinite(p.drop(columns='Current INS + magnetics')).all().all()
    assert (p['Plan + magnetics']<p['Plan only']).sum()==210
    assert (p['Plan + magnetics']>p['Plan only']).sum()==30
    for r in ref.itertuples():
        d=p.loc[(r.radius_m,r.scenario,slice(None)),:]
        assert len(d)==r.flights==40
        assert (d[r.method]<d['Plan only']).sum()==r.paired_median_better_than_plan_count
        np.testing.assert_allclose(d[r.method].median(),r.median_enroute_error_m,rtol=1e-7)
    fig=sheet(10,3.3)
    ax=fig.add_axes((.055,.08,.89,.84))
    for v in range(0,61,10):
        ax.axvline(v,c=LINE,lw=.95)
    for i,((rad,mode),g) in enumerate(a.groupby(['radius_m','scenario'],sort=False)):
        y=6-i-(1 if i>2 else 0)
        x=g.groupby('method').median_error_m.median()
        b,m=x['Plan only'],x['Plan + magnetics']
        ax.plot([0,60],[y,y],c=LINE,lw=.68)
        ax.plot([m,b],[y,y],c=PALE,lw=1.7)
        ax.scatter(b,y,marker='o',s=95,facecolor=BG,edgecolor=WARM,lw=2,zorder=3)
        ax.scatter(m,y,marker='D',s=53,facecolor=ICE,edgecolor=BG,lw=.6,zorder=4)
    ax.set(xlim=(-1,61),ylim=(-.45,6.45))
    ax.axis('off')
    write(fig,'plan')

if __name__=='__main__':
    drift()
    terrace()
    replay()
