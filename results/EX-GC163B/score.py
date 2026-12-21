"""Read completed GC163B records. No model imports required."""
import json
from pathlib import Path
import numpy as np
from scipy.stats import t

def spread(x):
    return np.std(x,ddof=1)

def interval(x):
    a=np.mean(x)
    h=t.ppf(.975,5)*spread(x)/np.sqrt(6)
    return [a,a-h,a+h]

rows=json.loads(Path('records.json').read_text())['rows']
assert len(rows)==14
full=[r for r in rows if r['h']==.001]
gates={'max_volume':max(r['vol_err'] for r in rows),
       'max_shape':max(r['shape_err'] for r in full),
       'max_probe':max(r.get('probe_err',0) for r in full),
       'max_direct':max(abs(r[k]['total']-r[k]['direct']) for r in rows if r['seed']==0 for k in ('pos','neg'))}
result={'checks':gates,'gates_pass':all(v<tol for v,tol in zip(gates.values(),(1e-7,1e-7,1e-4,.01)))}
arms={}
for mode in ('fixed','relaxed'):
    a=[r for r in full if r['mode']==mode]
    assert [r['seed'] for r in a]==list(range(6))
    half=next(r for r in rows if r['mode']==mode and r['h']==.0005)
    vals={k:np.array([r[k] for r in a]) for k in ['even','odd','rho','rho_stable','share','changed','rms']}
    for k in ('pos','neg'):
        vals[k]=np.array([r[k]['total'] for r in a])
        vals[k+'_probe']=np.array([np.mean(r[k]['probes']) for r in a])
        for r in a:
            assert abs(np.dot(r[k]['flavours'],[1,-2,9/7,-2/7])-r[k]['total'])<1e-9
    vals['even_probe']=(vals['pos_probe']+vals['neg_probe'])/2
    assert np.allclose(vals['pos'],vals['even']+vals['odd'],atol=1e-10,rtol=0)
    arms[mode]=vals
    ratio=spread(vals['even'])/spread(vals['pos'])
    omitted=[spread(np.delete(vals['even'],i))/spread(np.delete(vals['pos'],i)) for i in range(6)]
    result[mode]=dict(sd={k:spread(v) for k,v in vals.items()},
        means={k:interval(v) for k,v in vals.items()},ratio=ratio,omit=omitted,
        substantial=bool(ratio<=.5 and max(omitted)<1),half_delta=half['even']-a[0]['even'],
        probe_ratio=spread(vals['even_probe'])/spread(vals['pos_probe']),
        max_volume_cross=max(r['vol_cross'] for r in a))
    for r in a:
        print(mode,r['seed'],*(round(r[k]['total'],5) for k in ('pos','neg')),
              *(round(r[k],5) for k in ('even','odd','rho','rho_stable','share')))
diff=arms['relaxed']['even']-arms['fixed']['even']
result['contrast']=interval(diff)
result['half_flag']=bool(max(abs(result[k]['half_delta']) for k in arms)>.01)
result['contrast_resolved']=bool(np.prod(result['contrast'][1:])>0)
Path('summary.json').write_text(json.dumps(result,indent=2,allow_nan=False)+'\n')
