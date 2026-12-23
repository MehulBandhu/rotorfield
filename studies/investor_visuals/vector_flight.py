"""Check published vectors, reconstruct both corrections and draw the in-flight spread.
Run with Python, numpy, pandas and matplotlib. Use --export-counts only in the local
study checkout with the original recordings. No GPS or absolute times are exported.
"""
import argparse
from pathlib import Path
import json
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

ROOT = Path(__file__).resolve().parents[2]
E = ROOT / 'docs/evidence'
ASSETS = ROOT / 'docs/assets'
V = ['bx_ut', 'by_ut', 'bz_ut']
B = ['raw_total_nt', 'static_nt', 'final_nt']
COUNTS = E/'mmc5983ma-counts.csv'
NTPERCOUNT = 100000/16384

def counts_from_logs():
    study = ROOT/'studies/interference_study/flights_0044_0047'
    out = []
    for flight in (44,45):
        path = study/'input'/f'flight_{flight:04}'
        meta = json.loads((path/'meta.json').read_text())['mmc5983']
        assert (meta['chip'], meta['bandwidth_setting_hz'], meta['nt_per_count']) == ('MMC5983MA',100,NTPERCOUNT)
        a = pd.read_csv(path/'mmc5983.csv')
        assert (np.diff(a.seq)==1).all()
        use = (len(a)//2)*2
        # Time axis in this study starts at the first complete pair.
        times = a.t_trig.values[:use] + meta['conversion_s']/2
        mid = times.reshape(-1,2).mean(axis=1)
        t = mid-mid[0]
        native = pd.read_csv(study/'results'/f'flight_{flight}_native.csv')
        np.testing.assert_allclose(t,native.t,rtol=0,atol=1e-8)
        m = pd.read_csv(study/'results'/f'flight_{flight}_candidate_series.csv')
        good = m[m.evaluation_mask & (m.height_m>=10)]
        assert np.allclose(good.t.diff().dropna(),.05)
        start, duration = good.t.iloc[0], len(good)/20
        ix = np.repeat((t>=start)&(t<start+duration),2)
        records = a.iloc[:use].loc[ix,['pol','x','y','z']].copy()
        records.insert(0,'elapsed_s',times[ix]-mid[0]-start)
        records.insert(0,'pass_s',duration)
        out.append(records)
    pd.concat(out).to_csv(COUNTS,index=False,float_format='%.9f')

def verify():
    data = pd.read_csv(E/'rf-readings.csv')
    counts = pd.read_csv(COUNTS)
    assert list(counts)==['pass_s','elapsed_s','pol','x','y','z']
    assert list(data)==['pass_s','elapsed_s',*V,*B]
    assert len(counts)==2*len(data) and (counts[['x','y','z']].values>=0).all()
    assert (counts[['x','y','z']].values < 2**18).all()
    assert np.array_equal(counts.pass_s,np.repeat(data.pass_s.values,2))
    np.testing.assert_allclose(counts.elapsed_s.values.reshape(-1,2).mean(1),data.elapsed_s,rtol=0,atol=1e-9)
    pol = counts.pol.values
    assert (pol[::2]*pol[1::2]==-1).all()
    signed = (counts[['x','y','z']].values-131072)*pol[:,None]
    v = signed.reshape(-1,2,3).mean(1)*NTPERCOUNT/1000
    np.testing.assert_allclose(v,data[V],rtol=0,atol=1e-9)
    model = json.loads((E/'flight47-calibration-package.json').read_text())
    s,r = model['baseline_38'],model['selected_residual_47']
    fixed = (v-s['offset_ut'])@np.array(s['matrix']).T
    mag = np.linalg.norm(fixed,axis=1)
    x,y,z = (fixed/mag[:,None]).T
    f = np.column_stack([x,y,z,40*(x*x-z*z),40*(y*y-z*z),80*x*y,80*x*z,80*y*z])
    residual = (f-r['reference_feature_mean'])@r['coefficients']
    stages = np.column_stack([1000*np.linalg.norm(v,axis=1),1000*mag,1000*mag-residual])
    np.testing.assert_allclose(stages,data[B],rtol=0,atol=1e-6)
    for length,passage in data.groupby('pass_s'):
        assert (np.diff(passage.elapsed_s)>0).all()
        print(length,len(passage),passage[B].agg(['mean','std']).round(3),sep='\n')
    return data

def draw(data):
    plt.rcParams.update({'font.family':'DejaVu Sans','mathtext.fontset':'dejavusans',
                         'path.simplify':False,'axes.unicode_minus':True})
    bg,fg,sub = '#0d1117','#e4edf6','#b6c6d6'
    fig = plt.figure(figsize=(12,4.5),facecolor=bg,dpi=200)
    passes = list(data.groupby('pass_s'))
    for col,(length,part) in enumerate(passes):
        end,ticks = [(20,[0,5,10,15,20]),(55.05,[0,10,20,30,40,50,55])][col]
        for row,(key,limit,step,colour) in enumerate([(B[0],3000,2000,'#e88980'),(B[2],120,80,'#88b9ec')]):
            ax = fig.add_axes([.098+.466*col, (.56,.156)[row], .414,.369],facecolor=bg)
            delta = part[key]-part[key].mean()
            assert delta.abs().max()<limit
            ax.set(xlim=(0,end),ylim=(-limit,limit),xticks=ticks,yticks=[-step,0,step])
            ax.set_axisbelow(True)
            ax.grid(True,color='#263140',lw=.56)
            ax.axhline(0,color='#71849b',lw=.65)
            for side in ax.spines.values(): side.set_visible(False)
            ax.tick_params(colors=sub,length=0,pad=6,labelsize=11.5,labelbottom=row==1,labelleft=col==0)
            if col==0: ax.set_ylabel(r'$\Delta B$ (nT)',color=fg,fontsize=12.8,labelpad=9)
            if row==1: ax.set_xlabel(r'$t$ (s)',color=fg,fontsize=12.5,labelpad=5)
            ax.plot(part.elapsed_s,delta,lw=((1.25,1.05),(.82,.59))[row][col],color=colour,
                    solid_capstyle='round',solid_joinstyle='round')
            if row==0:
                # Both signals in the upper panels use an identical vertical scale.
                final = part['final_nt']-part['final_nt'].mean()
                ax.plot(part.elapsed_s,final,lw=.93,color='#88b9ec',solid_capstyle='round')
    fig.savefig(ASSETS/'vector-flight.png',dpi=200)
    plt.close(fig)

if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--export-counts',action='store_true')
    if parser.parse_args().export_counts: counts_from_logs()
    draw(verify())
