"""Record input content, not ZIP timestamps, before the particle-count audit."""
import hashlib,json
import numpy as np
from design import R
hashes={}
for mid in range(100):
 d=np.load(R/'inputs'/f'm{mid:03d}.npz');h=hashlib.sha256()
 for key in sorted(d.files):
  v=d[key];h.update(str((key,v.dtype.str,v.shape)).encode());h.update(v.tobytes())
 hashes[str(mid)]=h.hexdigest()
out=R/'validation/inputs_before_audit.json';assert not out.exists();out.write_text(json.dumps(hashes,indent=2));print('Recorded 100 paired mission input hashes')
