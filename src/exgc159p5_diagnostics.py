"""P5 secondary checks on archived configurations only. Run from P5 output directory."""
import json,math,statistics
from pathlib import Path
read=lambda n:json.loads(Path(n+'.json').read_text())
avg=statistics.mean
records=read('records')
summary=read('summary')
out={}
for L in (4,5):
    n=2*L
    table=[]
    for r in records:
        if r['L']!=L or r['job']>=6: continue
        c=r['cases']; h=r['h']
        def shift(p):
            return math.fsum(v*(x-y) for (_,v),x,y in zip(r['PV'],c[p]['scaled'],c[p]['log']))
        scale=lambda p: L**4/c[p]['volume']-1
        slopes=[shift(p)/scale(p) for p in c if p.startswith('m') and abs(scale(p))>1.e-8]
        D=statistics.median(slopes)
        def second(f):
            return [(f(f'b{i}_1')+f(f'b{i}_-1'))/h**2 for i in range(n)]
        obs=second(shift)
        pred=[D*w for w in second(scale)]
        table.append(dict(seed=r['seed'],slope=D,observed=avg(obs),predicted=avg(pred),
                          max_abs_error=max(abs(x-y) for x,y in zip(obs,pred))))
    u=summary['log'][str(L)]['blocks']['ub']
    out[L]=dict(check=table,mean_observed=avg(t['observed'] for t in table),
                mean_predicted=avg(t['predicted'] for t in table),
                adjacent_over_shuffled={m:u[str(m)]['centered']/u['1']['centered']*math.sqrt(m*(n-1)/(n-m)) for m in (2,4)})
Path('diagnostics.json').write_text(json.dumps(out,indent=1)+'\n')
