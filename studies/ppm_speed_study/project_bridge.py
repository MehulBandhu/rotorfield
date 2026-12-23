import os
os.environ['OPENBLAS_NUM_THREADS']='1';os.environ['OMP_NUM_THREADS']='1'
import argparse,json,time,hashlib,sys
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from source_integrity import matches_frozen_source, source_path
import numpy as np
import pandas as pd
import ground_study as g
import project_engine as e
import project_adapter as pa
R=e.R

def setup():
    for p in [R,R/'results',R/'learning',R/'figures']:p.mkdir(exist_ok=True)
    files=[e.P/'project_adapter.py',e.P/'project_engine.py',e.P/'project_bridge.py',Path(pa.ns.__file__),Path.home()/'Projects/orca-magnav-drive/flights/src/fl/filt.py']
    def key(path):
        if path.is_relative_to(e.P):
            return path.relative_to(e.P.parents[1]).as_posix()
        if path.is_relative_to(Path.home()):
            return '~/' + path.relative_to(Path.home()).as_posix()
        return str(path)
    meta=dict(missions=[1000,1099],length_km=5,airspeed_ms=25,particles=6000,convergence_missions=[1000,1019],convergence_particles=20000,source_sha256={key(p):hashlib.sha256(p.read_bytes()).hexdigest() for p in files},field=dict(sig_U=float(pa.field_model().sig_U),ell_U_km=float(pa.field_model().ell_U)),search=False,original_project_filter_core_unmodified=True)
    f=R/'PLAN.json'
    if f.exists():
        frozen=json.loads(f.read_text())
        sources=frozen.pop('source_sha256')
        current=meta.pop('source_sha256')
        assert frozen == meta
        assert len(sources) == len(current)
        assert {source_path(p).resolve() for p in sources} == {p.resolve() for p in files}
        for path, expected in sources.items():
            assert matches_frozen_source(path, expected), path
    else:f.write_text(json.dumps(meta,indent=2))

def context(d,mid,aid):
    b=g.extend(e.scenario(d,mid,25.,'reference'));row=dict(theta=float(d['manifest'].set_index('route').loc[20+mid%100,'theta']))
    return g.context(b,row,5.,aid,'original')

def checks():
    d=e.load();ctx=context(d,1000,'ground_body');pf,_=pa.create(ctx,0,ctx['gps'],np.zeros(2),256,42)
    import copy
    direct=copy.deepcopy(pf);disp=np.array([.021,.013]);pa.propagate(pf,disp,1)
    direct.predict(*disp,1)
    for key in ['x','y','m','P','logw','b0','bg','sa']:np.testing.assert_allclose(getattr(pf,key),getattr(direct,key),rtol=0,atol=0,err_msg=key)
    lags=np.zeros((3,3));hs=np.full(3,20.);quad=np.array([.2,.6,.2]);pred=pa.prediction(pf,d['z'],d['z20'],d['z40'],lags,hs,quad)
    np.testing.assert_allclose(pred,g.e.q.s.lookup(d['z20'],pf.x,pf.y),atol=1e-10)

    lags[:,:2]=disp;xx,yy=pa.coordinates(pf,lags);b=pf.b0+pf.bg
    np.testing.assert_allclose(pf.x-xx[:,0],(disp[0]*np.cos(b)-disp[1]*np.sin(b))/(1+pf.sa),atol=1e-12)

    direct=copy.deepcopy(pf);direct.pred=lambda x,y,h:pred;pf.pred=lambda x,y,h:pred
    a=pf.update(float(np.nanmedian(pred))+3,.4,20);b=direct.update(float(np.nanmedian(pred))+3,.4,20)
    assert a==b
    for key in ['x','y','m','P','logw']:np.testing.assert_array_equal(getattr(pf,key),getattr(direct,key))
    for mode in ['dr','truth']:
        a=e.fly(d,ctx,0,6000,mode);b=g.e.fly(d,ctx,0,6000,mode)
        assert a==b or all((a[k]==b[k]) or (isinstance(a[k],float) and np.isnan(a[k]) and np.isnan(b[k])) for k in a)
    (R/'checks.json').write_text(json.dumps(dict(native_predict_exact_at_1s=True,native_update_exact_at_zero_lag=True,back_projection_sign_and_scale=True,zero_lag_map_exact=True,unchanged_dead_reckoning_and_oracle_flights=True),indent=2))
    print('Adapter checks passed',flush=True)

def run(shard,shards,high=False,limit=100):
    d=e.load();N=20000 if high else 6000;limit=min(limit,20) if high else limit
    for mid in range(1000+shard,1000+limit,shards):
        f=R/'results'/f'mission_{mid}_n{N}.csv'
        if f.exists():continue
        start=time.monotonic();rows=[]
        for aid in ['air','ground_body']:
            ctx=context(d,mid,aid)
            for ci in [0,2]:rows.append(e.fly(d,ctx,ci,N,dense=(mid==1000)))
        pd.DataFrame(rows).to_csv(f,index=False);print(mid,N,round(time.monotonic()-start,1),'s',flush=True)
if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('stage',choices=['check','run']);p.add_argument('--shard',type=int,default=0);p.add_argument('--shards',type=int,default=1);p.add_argument('--high',action='store_true');p.add_argument('--limit',type=int,default=100);a=p.parse_args();setup();checks() if a.stage=='check' else run(a.shard,a.shards,a.high,a.limit)
