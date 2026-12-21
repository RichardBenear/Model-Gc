"""Score GC163E, including GC163D and GC155 controls from the repository or references.json."""
import json,csv
from pathlib import Path
d=json.loads(Path('results.json').read_text())
c=d['checks']
ref=Path('references.json')
if ref.exists():
    references=json.loads(ref.read_text())
else:
    references={'benchmark':json.loads(Path('../EX-GC155/scores.json').read_text())['A8']['uni_even_s1']}
    base=json.loads(Path('../EX-GC163D/summary.json').read_text())
    for L in ('4','6'): references[L]=base[L]['total']
rows={(r['P'],r['L'],r['s']):r for r in d['rows']}
assert len(rows)==75
for (p,l,s),r in rows.items():
    a,b=r['flavours']
    u=sum(w*(x+y)/2 for w,x,y in zip([1,-2,9/7,-2/7],a,b))
    assert abs(u-r['U'])<1e-7
    assert abs(r['density']-(r['U']-r['reference'])/l**4)<1e-14
gates={'benchmark':abs(c['GC155']-references['benchmark'])<1e-4,
       'bloch6':abs(c['bloch6']-c['direct6'])<1e-4,
       'volume':c['max_volume_error']<1e-9,
       'continuum':max(abs(x-y) for x,y in c['continuum'].values())<1e-7}
for p in (2,4):
    a,b,e=c[f'fd{p}']
    gates[f'fd{p}']=max(abs(a-b),abs(a-e))<.001
    for L in (4,64):
        a,b=c[f'stencil{p}_{L}']
        gates[f'stencil{p}_{L}']=abs(a-b)<1e-5
matched={}
for p in (2,4):
    matched[p]=[dict(L=L,error_percent=100*abs(r['excess']/r['reference']),
                    within_5pct=abs(r['excess']/r['reference'])<=.05)
                for L in [4,8,16,32,64] for r in [rows[p,L,4/L]]]
comparison=[]
for l in (4,6):
    for p in ((2,4) if l==4 else (2,)):
        u=rows[p,l,1]['U']
        for name,(v,lo,hi) in zip('ABC',references[str(l)]):
            comparison.append(dict(L=l,P=p,arm=name,random=v,regular=u,interval=[lo,hi],
                                   regular_minus_random=u-v,inside=lo<=u<=hi))
report=dict(gates=gates,matched=matched,comparison=comparison,
            reversal={p:rows[p,4,1]['excess']>0>rows[p,l,1]['excess'] for p,l in [(2,6),(4,8)]})
Path('summary.json').write_text(json.dumps(report,indent=2)+'\n')
with open('sweep.csv','w',newline='') as f:
    w=csv.writer(f)
    w.writerow(['P','L','mass_scale','max_ma','L_times_s','U','continuum','excess','excess_per_volume','absolute_relative_error'])
    for (p,l,s),r in sorted(rows.items()):
        w.writerow([p,l,s,1.2*s,l*s,r['U'],r['reference'],r['excess'],r['density'],abs(r['excess']/r['reference'])])
print(gates,matched)
