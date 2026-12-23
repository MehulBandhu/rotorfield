"""Bayesian comparison of translated survey profiles on the GSI Block-8 map."""
import argparse
import csv
import json
import subprocess
from pathlib import Path
from tempfile import TemporaryDirectory

import matplotlib as mpl
mpl.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.colors import LinearSegmentedColormap
from matplotlib.patches import Rectangle
from scipy.interpolate import RectBivariateSpline
from scipy.ndimage import map_coordinates, uniform_filter
import numpy as np

ROOT=Path(__file__).resolve().parents[2]
OUT=ROOT/'docs/assets'
SIGMA=21.0       # nT, illustrative independent Gaussian errors
SEED=20261221
TRUTH=(.2,3.)    # km, illustrative patch near a strong gradient in the survey
BG='#080f21'
ICE='#edf6ff'
SUB='#acbedb'
GOLD='#ffc472'
CYAN='#70f5e3'
GRID='#2b3856'

def example(data):
    with np.load(data/'truth80.npz') as a:
        field=a['map80']
        x0,y0=a['x'][0],a['y'][0]
        dx=float(a['dx'])
        assert np.isclose(dx,.1) and np.isclose(a['agl'],.08)
    route=json.loads((data/'routes_random2.json').read_text())['vertices_km'][1]
    idx=np.rint((route[0]-np.array([x0,y0]))/dx).astype(int)
    np.testing.assert_allclose(idx,[1599,1344])
    # Only this 23 km source window is needed. The centre is a stored simulation grid point.
    ix,iy=idx
    b=field[iy-115:iy+116,ix-115:ix+116].astype(float)
    assert np.isfinite(b).all() and b.shape==(231,231)
    def query(x,y):
        return map_coordinates(b,[115+10*y,115+10*x],order=1)
    u=np.arange(-50,51)/5
    gx,gy=np.meshgrid(u,u)
    x,y=gx.ravel(),gy.ravel()
    v=np.arange(-2,3)/4
    path=np.array([(h,t) for j,t in enumerate(v) for h in v[::(-1)**j]])
    assert np.allclose(np.linalg.norm(np.diff(path,axis=0),axis=1),.25)
    truth=np.flatnonzero((x==TRUTH[0])&(y==TRUTH[1])).item()
    pred=np.array([query(x+east,y+north) for east,north in path])
    observed=pred[:,truth]+np.random.default_rng(SEED).normal(0,SIGMA,len(path))
    results=[]
    # Exact marginal likelihood for a shared, unknown constant offset. Sequential
    # conditional Gaussian updates agree with the centred least-squares expression.
    res=observed[:,None]-pred
    logp=np.zeros(x.size)
    for n in range(1,len(path)+1):
        if n>1:
            innovation=res[n-1]-res[:n-1].mean(0)
            logp-=.5*innovation**2/(SIGMA**2*n/(n-1))
        offset=res[:n].mean(0)
        direct=-.5*((res[:n]-offset)**2).sum(0)/SIGMA**2
        np.testing.assert_allclose(logp,direct,rtol=2e-12,atol=2e-10)
        w=np.exp(logp-logp.max())
        w/=w.sum()
        ranked=np.sort(w)[::-1]
        threshold=ranked[np.searchsorted(ranked.cumsum(),.95)]
        mask=w>=threshold
        assert w[mask].sum()>=.95-1e-12 and w[w>threshold].sum()<.95
        best=int(w.argmax())
        results.append(dict(w=w,mask=mask,idx=best,fit=pred[:n,best]+offset[best],p=w[best]))
    assert results[0]['mask'].all() and results[-1]['idx']==truth
    assert [r['mask'].sum() for r in results[:12]]==[10201,7837,6771,4951,3836,1598,143,39,33,29,11,1]
    assert all(r['idx']==truth and r['mask'].sum()==1 for r in results[11:])
    return b,path,x,y,truth,pred,observed,results

def record(values):
    b,path,x,y,truth,pred,obs,states=values
    with (ROOT/'docs/evidence/gsi-sequence.csv').open('w',newline='') as f:
        writer=csv.writer(f,lineterminator='\n')
        writer.writerow('sample offset_east_km offset_north_km survey_nt observation_nt count_95 mass_95 max_p true_p best_east_km best_north_km'.split())
        for n,r in enumerate(states,1):
            k=r['idx']
            writer.writerow([n,*path[n-1],round(pred[n-1,truth],6),round(obs[n-1],6),
                             r['mask'].sum(),r['w'][r['mask']].sum(),r['p'],r['w'][truth],
                             x[k] if n>1 else '',y[k] if n>1 else ''])

def shade(b,center,span,N):
    axis=np.arange(-115,116)/10
    grid=RectBivariateSpline(axis,axis,b)
    q=(np.arange(N)+.5)/N*span-span/2
    z=grid(q+center[1],q+center[0])
    dy,dx=np.gradient(z*(N/span)/365)
    inv=1/np.sqrt(1+dx*dx+dy*dy)
    light=np.maximum(0,(.61*dx-.65*dy+.47)*inv)
    rim=np.maximum(0,(-.72*dx+.23*dy+.63)*inv)
    sheen=np.maximum(0,(.37*dx-.36*dy+.851)*inv)**20
    detail=np.clip((z-uniform_filter(z,size=int(N*.15)))/180,-1,1)
    cm=LinearSegmentedColormap.from_list('gsi',['#0d1538','#252657','#334179','#447ab4','#61b4cc','#a0d7de'],N=2048)
    rgb=cm(np.clip((z+350)/770,0,1))[...,:3]*255
    rgb*=np.clip(.5+.67*light+.2*detail,.26,1.33)[...,None]
    rgb+=sheen[...,None]*[36,48,54]+rim[...,None]**6*[19,16,50]
    gradient=np.maximum(np.hypot(dx,dy)*365*span/N,.001)
    for interval,radius,alpha in [(50,.63,.26),(200,.9,.36)]:
        dist=abs((z+interval*.5)%interval-interval*.5)/gradient
        amount=(alpha*np.exp(-.5*(dist/radius)**2))[...,None]
        rgb=rgb*(1-amount)+np.array([206,226,255])*amount
    return np.clip(rgb,0,255).astype(np.uint8)

def create(values,dpi=136):
    b,path,x,y,truth,pred,obs,states=values
    mpl.rcParams.update({'font.size':12,'text.color':ICE,'axes.labelcolor':SUB,'axes.edgecolor':GRID,
                         'xtick.color':SUB,'ytick.color':SUB,'mathtext.fontset':'dejavusans',
                         'xtick.major.size':0,'ytick.major.size':0,'axes.facecolor':BG})
    f=plt.figure(figsize=(12,6),dpi=dpi,facecolor=BG)
    main=f.add_axes([.061,.126,.412,.824])
    main.imshow(shade(b,(0.,0.),20.2,1350),origin='lower',extent=(-10.1,10.1,-10.1,10.1),interpolation='lanczos')
    main.set(xticks=[-10,-5,0,5,10],yticks=[-10,-5,0,5,10],xlabel=r'$E$ (km)',ylabel=r'$N$ (km)')
    main.tick_params(pad=6,labelsize=11)
    main.grid(lw=.45,alpha=.21,color=ICE)
    main.set_xlim(-10.1,10.1);main.set_ylim(-10.1,10.1)
    candidates=main.scatter([],[],s=5,facecolors=GOLD,edgecolors='none',zorder=3)
    ring=main.scatter([],[],s=405,edgecolor=GOLD,facecolors='none',linewidths=1.1,zorder=4)
    box=Rectangle((0,0),1,1,edgecolor=ICE,facecolor='none',lw=1.2,zorder=5)
    main.add_patch(box)
    # Local coordinates only. No source-map pixels on this panel until one
    # candidate contains at least 95% of the mass.
    patch=f.add_axes([.568,.526,.205,.41])
    patch.set(xlim=(-.56,.56),ylim=(-.56,.56),xticks=[-.5,0,.5],yticks=[-.5,0,.5])
    patch.set_xticklabels(['−0.5','0','0.5 km'])
    patch.set_yticklabels(['−0.5','0','0.5'])
    patch.tick_params(pad=5,labelsize=10.7)
    k=states[11]['idx']
    inset=patch.imshow(shade(b,(x[k],y[k]),1.12,540),extent=(-.56,.56,-.56,.56),origin='lower',interpolation='lanczos')
    assert np.all(pred[:,k]==pred[:,truth])
    patch.plot(*path.T,c='#8596bd',lw=.9,alpha=.63,ls=(0,(2,3)))
    patch.scatter(*path.T,s=22,lw=.9,edgecolor='#97accf',facecolor=BG,zorder=2)
    shadow,=patch.plot([],[],c=BG,linewidth=3.8,zorder=3)
    sampled,=patch.plot([],[],c=ICE,lw=1.45,zorder=4)
    sites=patch.scatter([],[],s=30,lw=.85,edgecolor=BG,facecolor=CYAN,zorder=5)
    head=patch.scatter([],[],s=92,facecolor=ICE,edgecolor=BG,linewidth=1.2,zorder=6)
    pulse=patch.scatter([],[],s=175,edgecolor=ICE,facecolor='none',lw=1,zorder=5)
    numbers=[]
    for i,(symbol,colour) in enumerate([(r'$n$',ICE),(r'$N_{95\%}$',GOLD),(r'$p_{\rm max}$',CYAN)]):
        high=.917-.15*i
        f.text(.836,high,symbol,fontsize=13,color=SUB,va='center')
        numbers.append(f.text(.836,high-.065,'',fontsize=20,weight='normal',color=colour,va='center'))
    ax=f.add_axes([.568,.126,.394,.253])
    ax.set(xlim=(.5,25.5),ylim=(-240,490),xticks=[1,5,10,15,20,25],yticks=[-200,0,200,400],xlabel=r'$n$',ylabel='nT')
    ax.tick_params(pad=5,labelsize=11)
    ax.spines[['top','right']].set_visible(False)
    ax.grid(lw=.6,color=GRID,alpha=.9)
    ax.axhline(0,lw=.7,color=SUB,alpha=.35)
    expected,=ax.plot([],[],color=ICE,lw=1.75,alpha=.94)
    measures=ax.scatter([],[],s=26,facecolor=CYAN,edgecolor=BG,linewidths=.75,zorder=6)
    bar=ax.axvline(1,lw=.7,ls=(0,(3,3)),color=SUB,alpha=.67)
    def update(n,frac=0.):
        r=states[n-1];mask=r['mask'];count=int(mask.sum())
        candidates.set_offsets(np.c_[x[mask],y[mask]])
        candidates.set_sizes([float(np.interp(np.log10(count),[0,1,2,3,4],[45,35,15,4.8,1.7]))])
        candidates.set_alpha(float(np.interp(np.log10(count),[0,1.5,3,4],[1,1,.8,.48])))
        lock=count==1
        ring.set_visible(lock);box.set_visible(lock);inset.set_visible(lock)
        if lock:
            j=r['idx']
            assert j==k
            ring.set_offsets([[x[j],y[j]]]);box.set_xy((x[j]-.5,y[j]-.5))
        pos=path[n-1]+frac*(path[min(n,24)]-path[n-1])
        for artist in shadow,sampled:
            artist.set_data(*np.vstack([path[:n],pos]).T)
        sites.set_offsets(path[:n])
        head.set_offsets([pos]);pulse.set_offsets([pos]);pulse.set_sizes([159+frac*100]);pulse.set_alpha(.7-frac*.6)
        numbers[0].set_text(f'{n} / 25')
        numbers[1].set_text(f'{count:,}')
        numbers[2].set_text('<0.1%' if r['p']<.001 else ('>99.9%' if r['p']>.999 else f"{r['p']*100:.1f}%"))
        seq=np.arange(1,n+1)
        expected.set_data(seq,r['fit'])
        assert np.all((-240<r['fit'])&(r['fit']<490))
        measures.set_offsets(np.c_[seq,obs[:n]])
        bar.set_xdata([n,n])
    return f,update

def main():
    parser=argparse.ArgumentParser()
    parser.add_argument('data',type=Path,help='Orca present/data folder')
    parser.add_argument('--preview',type=Path)
    args=parser.parse_args()
    values=example(args.data)
    f,update=create(values)
    for n in range(1,26):
        update(n)
        if args.preview and n in (2,8,12,25):
            f.savefig(args.preview/f'match-{n}.png')
    if args.preview:
        return
    record(values)
    f.savefig(OUT/'gsi-sequence.png',dpi=190)
    with TemporaryDirectory() as work:
        cmd=['img2webp','-loop','0','-lossy','-q','91','-m','3']
        # Bayes updates are discrete. Interpolate just the cursor between the fixed samples.
        for n in range(1,26):
            duration=820 if n<=12 else 470
            frames=10 if n<=12 else (6 if n<25 else 1)
            for j in range(frames):
                update(n,j/frames)
                delay=round(duration*(j+1)/frames)-round(duration*j/frames)
                if j==0:
                    delay+={1:550,12:900,25:2380}.get(n,0)
                p=Path(work)/f'{n:02}-{j:02}.png'
                f.savefig(p,pil_kwargs={'compress_level':1})
                cmd.extend(['-d',str(delay),str(p)])
        subprocess.run(cmd+['-o',str(OUT/'gsi-sequence.webp')],check=True)
    plt.close(f)
if __name__=='__main__':
    main()
