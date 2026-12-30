"""Recompute the decision from archived pair data. No evolution code required."""
from pathlib import Path
import json
import numpy as np
from scipy.stats import rankdata

root=Path(__file__).resolve().parents[1]/"results/EX-GC237"
rows=json.loads((root/'scores.json').read_text())
assert len(rows)==8
def corr(x,y):
    return np.corrcoef(rankdata(x),rankdata(y))[0,1]

for r in rows:
    z=np.load(root/f"seed{r['seed']}.npz")
    assert not np.isin(z['endpoints'],r['sites']).any()
    assert len(set(zip(*z['endpoints'])))==3036
    diff=np.diff(z['length'][:,[0,1,0,2]],axis=1)[:,::2]
    delay=z['probe'][1:,0]-z['probe'][0,0]
    scores=np.array([[[corr(d[k],delay[k]),corr(d[1-k],delay[k])] for k in range(2)] for d in diff])
    repeat=[corr(*diff[:,k]) for k in range(2)]
    for k,s in enumerate(r['sources']):
        assert np.isclose(repeat[k],s['repeat'])
        for j,m in enumerate(s['maps']):
            assert np.allclose(scores[j,k],[m['rho'],m['wrong']],atol=1e-10)
    same,wrong=scores.mean(1).T
    passed=bool(min(same)>=.30 and min(same-wrong)>=.15 and np.mean(repeat)>=.5)
    print(r['seed'],*(round(v,4) for v in [*same,*(same-wrong),np.mean(repeat)]),passed)
