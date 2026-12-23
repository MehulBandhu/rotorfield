"""Rebuild shareable plot inputs from local, read-only research files."""
from pathlib import Path
import json
import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[3]
S = ROOT/'studies/interference_study'
F = S/'flights_0044_0047'
M = S/'flights_0050_0051/full_maps/results'
E = ROOT/'docs/evidence'

def field(v,package):
    s=package['baseline_38']
    t=package['selected_residual_47']
    w=(v-s['offset_ut'])@np.array(s['matrix']).T
    amplitude=np.linalg.norm(w,axis=1)
    a,b,c=(w/amplitude[:,None]).T
    q=40*np.column_stack([a*a-c*c,b*b-c*c,2*a*b,2*a*c,2*b*c])
    X=np.column_stack([a,b,c,q])
    return amplitude*1000,amplitude*1000-(X-t['reference_feature_mean'])@t['coefficients']

def observations():
    package=json.loads((E/'flight47-calibration-package.json').read_text())
    old=pd.read_csv(E/'flight44-47-high-altitude-samples.csv')
    saved=pd.read_csv(E/'flight-tl-traces.csv')
    native=[]
    for i in (44,45):
        p=pd.read_csv(F/f'results/flight_{i}_candidate_series.csv')
        d=p[p.evaluation_mask&(p.height_m>=10)]
        np.testing.assert_allclose(d[['t','residual_TL_static47']],saved.loc[saved.flight==i,['t','residual_TL_static47']],atol=.0001,rtol=0)
        assert np.allclose(d.t.diff().dropna(),.05)
        a=pd.read_csv(F/f'results/flight_{i}_native.csv')
        a=a[(a.t>=d.t.iloc[0])&(a.t<d.t.iloc[-1]+.05)].copy()
        v=a[['bx_ut','by_ut','bz_ut']].to_numpy()
        np.testing.assert_allclose(np.linalg.norm(v,axis=1)*1000,a.raw_total_nt,atol=1e-6)
        a['static_nt'],a['final_nt']=field(v,package)
        o=old[old.flight==i]
        sub=a[a.t.isin(o.t)]
        assert len(sub)==len(o)
        np.testing.assert_allclose(sub.final_nt,o.native_corrected_total_nt,atol=1e-6)
        a['pass_s']=len(d)/20
        a['elapsed_s']=a.t-d.t.iloc[0]
        print(i,len(a),a[['raw_total_nt','static_nt','final_nt']].agg(['std','min','max','mean']).round(3))
        native.append(a[['pass_s','elapsed_s','bx_ut','by_ut','bz_ut','raw_total_nt','static_nt','final_nt']])
    pd.concat(native).to_csv(E/'rf-readings.csv',index=False,float_format='%.9f')
    path=pd.read_csv(M/'flight50_farthest_run_0p5s.csv')
    p=pd.read_csv(M/'flight50_all_recorded_0p5s.csv')
    p=p[p.map_ok & p.fully_powered].copy()
    assert len(p)==564 and len(path)==56 and np.allclose(np.diff(path.bin_start_s),.5)
    p['elapsed_s']=p.bin_start_s-path.bin_start_s.iloc[0]
    p['excursion']=p.bin_start_s.isin(path.bin_start_s).astype(int)
    np.testing.assert_allclose(p[p.excursion==1].mean_nt,path.mean_nt)
    p[['elapsed_s','right_m','forward_m','mean_nt','pressure_m','hacc_m','excursion']].to_csv(E/'rf-track.csv',index=False,float_format='%.7f')
    path['elapsed_s']=path.t-path.t.iloc[0]
    path['return_leg']=(path.direction=='Return').astype(int)
    path[['elapsed_s','right_m','forward_m','mean_nt','pressure_m','lidar_m','hacc_m','speed_m_s','return_leg']].to_csv(E/'rf-transect.csv',index=False,float_format='%.7f')

def loss():
    d=np.load(F/'tl_animation/objective_slice.npz')
    x,y=np.meshgrid(d['x'],d['y'])
    v=np.stack((np.ones_like(x),x,y,x*x,x*y,y*y),axis=-1).reshape(-1,6)
    c=np.linalg.lstsq(v,(d['objective_nt']**2).ravel(),rcond=None)[0]
    np.testing.assert_allclose(np.sqrt(v@c),d['objective_nt'].ravel(),atol=1e-8,rtol=0)
    np.testing.assert_allclose(d['directions_standardized'][:,0]/d['feature_scales'],d['fitted_coefficients'],atol=1e-7)
    np.testing.assert_allclose(d['fitted_coefficients'],json.loads((E/'flight47-calibration-package.json').read_text())['selected_residual_47']['coefficients'],atol=1e-7)
    payload={name:d[name].tolist() for name in ['directions_standardized','feature_scales','fitted_coefficients','exploration_points','gradient_path']}
    payload['squared_objective_nt2']=c.tolist()
    (E/'rf-calibration.json').write_text(json.dumps(payload,indent=1)+'\n')
    print('RMS scores',np.sqrt([c[0],sum(c[[0,1,3]])]),c)
if __name__=='__main__':
    observations()
    loss()
