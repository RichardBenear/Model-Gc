"""P17 read-only check of compact records. Run next to results.json."""
import numpy as np
import json
from pathlib import Path
d=json.loads(Path(__file__).with_name("results.json").read_text())
for key,rows in d.items():
    if key in ('long','weak','hess'): continue
    for r in rows:
        if 'a' not in r: continue
        A,B=np.split(np.array(r['x']),2)
        n=len(A)
        C=np.cos(np.arange(n)*2*np.pi/n)
        assert max(abs(A.mean()),abs(B.mean()))<1e-11
        assert abs(2*C@A/n+r['a'])<1e-11
        assert abs(-2*C@B/n/r['a']-r['ratio'])<1e-10
        assert r['good']==(r['res']<max(1e-10,1e-5*abs(r['src'])))
        if key=='actual':
            print(r['a'],r['src'],r['ratio'],r['res'],max(abs(np.array(r['means'])))/abs(r['src']),r['good'])
for r in d['hess']:
    print(r['name'],r['a'],sum(np.array(r['eig'])<0),min(abs(np.array(r['eig']))))
