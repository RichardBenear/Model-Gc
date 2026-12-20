"""Run in P4 records folder. Summarize four-sign mixed log determinants."""
import json,math,csv
from pathlib import Path
import numpy as np
from scipy.stats import t
def calc(r):
    h=r['h']
    assert len(r['cases'])==19 and r['check']['all_ok']
    def weighted(points):
        # Sum each flavour's signed differences first.
        return math.fsum(w*math.fsum(k*r['cases'][q]['log'][i] for q,k in points)
                         for i,(_,w) in enumerate(r['PV']))
    x=dict(L=r['L'],seed=r['seed'],N=r['N'],job=r['job'],h=h,n=r['n'])
    for i,f in enumerate('ufg'):
        key=lambda a:'0'*i+a+'0'*(2-i)
        x[f+f]=weighted([(key('+'),1),(key('-'),1),('000',-2)])/h**2
        for j in range(i+1,3):
            ps=[]
            for a in '+-':
                for b in '+-':
                    q=list('000');q[i]=a;q[j]=b
                    ps.append((''.join(q),1 if a==b else -1))
            x[f+'ufg'[j]]=weighted(ps)/(4*h*h)
    x['translated_difference']=x['uf']-x['ug']
    x['common']=(x['uf']+x['ug'])/2
    x['common_residual']=x['common']-5*x['uu']/32
    x['max_one']=max(c['one'] for c in r['cases'].values())
    x['max_rel_vol']=max(abs(c['volume']/r['L']**4-1) for c in r['cases'].values())
    return x
def stat(x):
    m=np.mean(x);sd=np.std(x,ddof=1);se=sd/np.sqrt(len(x));w=se*t.ppf(.975,len(x)-1)
    return dict(mean=m,se=se,ci=[m-w,m+w],rms=np.mean(np.square(x))**.5)
def score():
    data=[json.loads(p.read_text()) for p in sorted(Path('.').glob('L*_s*.json'))]
    if Path('records.json').exists():data=json.loads(Path('records.json').read_text())
    xs=[calc(r) for r in data]
    assert len(set((x['L'],x['job']) for x in xs))==len(xs)
    keys=['uu','ff','gg','uf','ug','fg','translated_difference','common','common_residual']
    out={}
    for L in (4,5):
        rows=[x for x in xs if x['L']==L and x['job']<6]
        if len(rows)>=2:
            out[str(L)]={k:stat([x[k] for x in rows]) for k in keys}
    base=next(x for x in xs if x['L']==4 and x['job']==0)
    for r in xs:
        if r['job'] in (6,7):
            out['half_strain' if r['job']==6 else 'double_steps']={k:r[k]-base[k] for k in keys}
    out['qc']=dict(max_one=max(x['max_one'] for x in xs),max_rel_vol=max(x['max_rel_vol'] for x in xs),
                   geodesic_max=max(max(r['check'][k] for k in ('endpoint','tangent')) for r in data),
                   cpu_s=sum(r['cpu_s'] for r in data))
    with open('mixed.csv','w',newline='') as f:
        w=csv.DictWriter(f,fieldnames=list(xs[0])); w.writeheader();w.writerows(xs)
    Path('records.json').write_text(json.dumps(data,indent=1)+'\n')
    Path('mixed_summary.json').write_text(json.dumps(out,indent=1,allow_nan=False)+'\n')
if __name__=='__main__': score()
