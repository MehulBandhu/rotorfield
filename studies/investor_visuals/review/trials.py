"""Paired, fixed-route survey replay. Uses the external Orca research environment."""
import csv
from pathlib import Path
import sys
import numpy as np
from concurrent.futures import ProcessPoolExecutor

ROOT = Path(__file__).resolve().parents[3]
E = ROOT / 'docs/evidence'
D = np.linspace(0, 10, 101)
TRACKS = ['reference', 'short_passes', 'moving_pass']

def setup(worktree):
    global ns, ground, pools, original
    src = Path(worktree).resolve()
    sys.path[:0] = [str(src/k) for k in ('simstudy/src','flights/src','present')]
    import navsim as ns
    ground = ns.Ground()
    original = ns.sensor_noise
    a = np.genfromtxt(E/'flight-tl-traces.csv', delimiter=',', names=True)
    passes = [a['residual_TL_static47'][a['flight']==i] for i in (44,45)]
    track = np.genfromtxt(E/'rf-transect.csv', delimiter=',', names=True)
    def averaged(x, size):
        v = x[:len(x)//size*size].reshape(-1, size).mean(axis=1)
        return v-v.mean()
    pools = [[averaged(x,20) for x in passes], [averaged(track['mean_nt'],2)]]
    assert [len(x) for pool in pools for x in pool] == [19,55,28]

def extra(pool, seed, count):
    rng = np.random.default_rng([seed,852])
    pieces = []
    for _ in range((count+7)//8):
        source = pool[rng.integers(len(pool))]
        start = rng.integers(len(source)-7)
        pieces.append(source[start:start+8])
    return np.concatenate(pieces)[:count]

def trial(i):
    seed = 121000+i
    x,y,s = ns.load_route(f'b{i}')
    assert s[-1] >= 10
    d = np.r_[s[s < 10-1e-8], 10.]
    sub = (np.interp(d,s,x), np.interp(d,s,y), d)
    records = []
    for arm in range(len(TRACKS)):
        def noise(rng, n, sigma, n_avg, psi):
            v, details = original(rng, n, sigma, n_avg, psi)
            if arm:
                v = v+extra(pools[arm-1], seed, n)
            return v, details
        ns.sensor_noise = noise
        try:
            r = ns.fly(ground, sub, seed, opts={'sensor':'ground'})
        finally:
            ns.sensor_noise = original
        if records:
            for k in ['t','d','x','y','dr_err','dx','dy']:
                np.testing.assert_array_equal(records[0][k],r[k])
        assert r['d'][-1]==10 and np.all(np.diff(r['d'])>0)
        assert np.isfinite([r['err'],r['dr_err']]).all()
        records.append(r)
    def interp(k,r):
        return np.interp(D,r['d'],r[k])*1000
    return np.column_stack([interp('dr_err',records[0])] + [interp('err',r) for r in records])

if __name__ == '__main__':
    with ProcessPoolExecutor(max_workers=4, initializer=setup, initargs=(sys.argv[1],)) as executor:
        out = []
        for i, res in enumerate(executor.map(trial,range(100)),1):
            out.append(res)
            if i%10==0:
                print('Finished',i)
    with open(E/'rf-drift-trials.csv','w',newline='') as file:
        w = csv.writer(file)
        w.writerow(['route','seed','km','dr_m',*[name+'_m' for name in TRACKS]])
        for i,res in enumerate(out):
            for km,row in zip(D,res):
                w.writerow([f'b{i}',121000+i,f'{km:.1f}',*[f'{a:.5f}' for a in row]])
    ends=np.array(out)[:,-1,:]
    print('p10, median, p90, worst',np.percentile(ends,[10,50,90,100],axis=0))
    print('better',np.sum(ends<ends[:,0,None],axis=0))
