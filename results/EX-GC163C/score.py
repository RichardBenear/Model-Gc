"""Compare the intermediate arm with archived GC163B A and C."""
import sys,json
from pathlib import Path
import numpy as np
from scipy.stats import t
prior=Path(sys.argv[1] if len(sys.argv)>1 else '../EX-GC163B/records.json')
old=json.loads(prior.read_text())['rows']
new=json.loads(Path('records.json').read_text())['rows']
assert len(new)==7 and len(old)==14
def triple(s,h=.001):
    def get(seq,mode):
        r,=[v for v in seq if v['seed']==s and v['h']==h and v.get('mode')==mode]
        for k in ('pos','neg'):
            assert abs(np.dot(r[k]['flavours'],[1,-2,9/7,-2/7])-r[k]['total'])<1e-9
        assert abs(r['even']-(r['pos']['total']+r['neg']['total'])/2)<1e-9
        return r
    a,b,c=get(old,'fixed'),get(new,None),get(old,'relaxed')
    assert a['N']==b['N']==c['N']
    return a,b,c

def estimate(v):
    m=v.mean()
    width=t.ppf(.9875,5)*np.std(v,ddof=1)/np.sqrt(6)
    return dict(mean=m,interval=[m-width,m+width],resolved=bool(abs(m)>width),
                leave_one_out=[np.delete(v,i).mean() for i in range(6)])

cases=[triple(i) for i in range(6)]
arr={k:np.array([[v[k] for v in group] for group in cases]) for k in ('even','odd','rms','changed')}
a,b,c=arr['even'].T
delta=np.diff(arr['even'],axis=1)
half=np.diff([v['even'] for v in triple(0,.0005)])
checks=dict(closure=max(abs(delta.sum(axis=1)-(c-a))),
            direct=max(abs(r[k]['direct']-r[k]['total']) for r in new if r['seed']==0 for k in ('pos','neg')),
            **{k:max(r[k] for r in new) for k in ('volume_error','minV_error','cross_error')})
out=dict(checks=checks,passed=all(v<tol for v,tol in zip(checks.values(),[1e-10,.01,1e-7,1e-7,1e-7])),
         half_shifts=(half-delta[0]).tolist(),half_flag=bool(max(abs(half-delta[0]))>.01),
         means={k:v.mean(axis=0).tolist() for k,v in arr.items()},
         contrasts=delta.tolist(),preparation=estimate(b-a),readjustment=estimate(c-b),net=(c-a).mean())
Path('summary.json').write_text(json.dumps(out,indent=2,allow_nan=False)+'\n')
print(np.column_stack([a,b,c,delta]))
print(json.dumps(out))
