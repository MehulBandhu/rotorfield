"""Check the quantitative claims, links, and motion alternatives in a built review."""
from pathlib import Path
import base64
import hashlib
import json
import re
import numpy as np
import pandas as pd
from PIL import Image
from measurements import field
from preview import ROOT, FILES, page

e=ROOT/'docs/evidence'
a=ROOT/'docs/assets'
pack=json.loads((e/'flight47-calibration-package.json').read_text())
data=pd.read_csv(e/'rf-readings.csv')
for (length,s),n,sd in zip(data.groupby('pass_s'),[828,2329],[[229.2,56.1,25.4],[840,22.8,21.9]],strict=True):
    assert len(s)==n and s.elapsed_s.is_monotonic_increasing and s.elapsed_s.max()<length
    v=s[['bx_ut','by_ut','bz_ut']].to_numpy()
    values=np.column_stack([1000*np.linalg.norm(v,axis=1),*field(v,pack)])
    np.testing.assert_allclose(values,s[['raw_total_nt','static_nt','final_nt']],rtol=0,atol=2e-6)
    np.testing.assert_allclose(values.std(axis=0,ddof=1),sd,rtol=0,atol=.05)
imu=pd.read_csv(e/'inertial-windows.csv')
assert imu.flight.nunique()==6
for time,n,med,q in [(10,73,2.81,6.73),(30,61,42.31,72.63),(60,43,254.16,451.28)]:
    r=imu.loc[imu.horizon_s==time,'error_vs_gps_m']
    assert len(r)==n
    np.testing.assert_allclose(np.percentile(r,[50,90]),[med,q],atol=.005,rtol=0)
track=pd.read_csv(e/'rf-track.csv')
short=pd.read_csv(e/'rf-transect.csv')
assert len(track)==564 and len(short)==56
np.testing.assert_allclose(track[track.excursion==1].mean_nt,short.mean_nt)
np.testing.assert_allclose(short.groupby('return_leg').pressure_m.median(),[5.6,10.8],atol=.05)
d=pd.read_csv(e/'rf-drift-trials.csv')
cols=['dr_m','reference_m','short_passes_m','moving_pass_m']
assert len(d)==10100 and d.route.nunique()==d.seed.nunique()==100
assert np.isfinite(d[cols]).all().all() and (d[cols]>=0).all().all()
for name,p in d.groupby('route'):
    assert (p.seed==121000+int(name[1:])).all()
    np.testing.assert_allclose(p.km,np.arange(101)/10)
end=d[d.km==10][cols].values
np.testing.assert_array_equal((end<end[:,0,None]).sum(axis=0),[0,100,93,23])
np.testing.assert_array_equal(np.rint(np.percentile(end,[50,90,100],axis=0)),
    [[327,21,49,675],[610,62,194,1223],[1259,102,1042,2180]])
print('Verified native readings, flight track, 100 paired runs and all endpoint statistics.')
profile=pd.read_csv(e/'rf-section.csv')
np.testing.assert_allclose(profile.distance_km,np.arange(1001)/100)
fall=profile.anomaly_nt.iloc[301]-profile.anomaly_nt.iloc[340]
assert 600<fall<603
print('Verified the opening profile against its sampled values.')
index=page('README.review.md')
methods=page('docs/field-notes.md')
assert not re.search('emag|rf-search|tile-search|flight[s ]+0*[0-9]',index+methods,re.I)
html=(ROOT/'RotorField-review.html').read_text()
body=html.split('<script>')[0]
for ref in re.findall(r'href="#([^"]+)"',body):
    assert f'id="{ref}"' in body,ref
assert 'src="docs/assets' not in body and 'src="assets/' not in body
assert body.count('data-proof=')==len(FILES) and body.count('alt=""')==len(FILES)+1
assert '<figcaption' not in body and '<textarea rows="2"></textarea>' in html
records=json.loads(html.split('const assets=',1)[1].split('\n',1)[0])
assert len(records)==len(FILES)
for record in records:
    for src in [record['main'],record['still']]:
        if src is None:
            continue
        data=(a/src['name']).read_bytes()
        assert base64.b64decode(src['src'].split(',')[1])==data
        assert src['sha256']==hashlib.sha256(data).hexdigest()
    if record['still']:
        name=record['main']['name']
        im=Image.open(a/name)
        still=Image.open(a/record['still']['name'])
        assert abs(im.height-im.width*still.height/still.width)<1.0
        # WebP can coalesce identical frames as the numerical search converges.
        assert im.n_frames>90
        assert im.info['loop']==0
        im.seek(im.n_frames-1)
        im.load()
        assert im.info['timestamp']+im.info['duration']=={'rf-fit.webp':12275,'rf-paired.webp':11000,'rf-section.webp':12150}[name]
        print(name,im.n_frames,'frames, final hold',im.info['duration'],'ms')
print('Verified article anchors, asset integrity, motion alternatives and empty approval fields.')
