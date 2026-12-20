"""Analyze completed P2d JSON records in cwd, with ../torus_response.json.
Optional argument is the repository root for archived GC151 L8 controls.
"""
import os
for k in ('OPENBLAS_NUM_THREADS','MKL_NUM_THREADS','OMP_NUM_THREADS'): os.environ[k]='1'
import json,sys,platform
from pathlib import Path
import numpy as np,scipy
from scipy.stats import t
import exgc159p2d as D
root=Path(sys.argv[1]) if len(sys.argv)>1 else Path(__file__).resolve().parents[1]
data=json.loads(Path('records.json').read_text()) if Path('records.json').exists() else [json.loads(p.read_text()) for p in sorted(Path('.').glob('L*_s*.json'))]
assert len(data)==len(set((r['L'],r['seed']) for r in data))
assert all((r['L'],r['seed']) in D.jobs and r['passed'] and len(r['probes'])==3 for r in data)
assert len(set(p['phase_seed'] for r in data for p in r['probes']))==len(data)*3
Path('records.json').write_text(json.dumps(data,indent=1)+'\n')
cont={q['L']:q['total'] for q in json.loads(Path('../torus_response.json').read_text())['rows'] if q['R']==32}
def stat(x):
    n=len(x); u=np.mean(x); sd=np.std(x,ddof=1); se=sd/n**.5; h=t.ppf(.975,n-1)*se
    return dict(n=n,mean=u,sd=sd,se=se,ci=[u-h,u+h])
def across(g,field,drop=None):
    keys=[L for L in g if L!=drop]
    u=np.mean([g[L][field] for L in keys])
    v=np.array([(g[L]['se']/L**4)**2 for L in keys])
    df=v.sum()**2/sum(w*w/(g[L]['n']-1) for w,L in zip(v,keys))
    se=v.sum()**.5/len(keys)
    h=t.ppf(.975,df)*se
    return dict(mean=u,se=se,df=df,ci=[u-h,u+h])
def control(seed):
    p=root/'results'/'EX-GC151'/'records'/('L8_R_s%03d.json'%seed)
    r=json.loads(p.read_text())['out']
    return r['N'],r['Pi']['uni']
def score():
    groups={}; paired=[];qc=[]
    allrows=[]
    for L in (4,5,6,8):
        rows=[r for r in data if r['L']==L]
        if len(rows)<2: continue
        for r in rows:
            for g in r['geometry']:
                qc.append([abs(g['volume']/L**4-1),g['onesided'],g['incomplete'],g['minV']])
            for p in r['probes']:
                val=sum(c*(v+w) for c,v,w in zip([1,-2,9/7,-2/7],p['contact'],p['pair']))
                assert abs(val-p['Pi'])<1e-9
            if L==8:
                N,old=control(r['seed']); assert N==r['N']
                paired.append([old,r['probes'][0]['Pi']])
        a=np.array([[p['Pi'] for p in r['probes']] for r in rows])
        y=a.mean(axis=1)
        st=stat(y); within=np.var(a,axis=1,ddof=1).mean()
        between=st['sd']**2-within/3
        groups[L]=dict(**st,median=np.median(y),density=st['mean']/L**4,continuum=cont[L],
                       excess_density=(st['mean']-cont[L])/L**4,
                       excess_ci=[(x-cont[L])/L**4 for x in st['ci']],
                       probe_sd=within**.5,three_probe_sd=(within/3)**.5,
                       between_unclipped=between,between_sd=max(between,0.)**.5,
                       per_seed=[dict(seed=r['seed'],N=r['N'],mean=m,sd=sd) for r,m,sd in zip(rows,y,a.std(axis=1,ddof=1))])
        allrows.extend([(L,r['seed'],r['N'],m,sd) for r,m,sd in zip(rows,y,a.std(axis=1,ddof=1))])
    np.savetxt('locations.csv',allrows,delimiter=',',fmt=['%d','%d','%d','%.12g','%.12g'],header='L,seed,points,mean_response,probe_sd',comments='')
    out=dict(groups=groups,missing=[x for x in D.jobs if x not in [(r['L'],r['seed']) for r in data]],
             max_relative_volume_error=max(x[0] for x in qc),max_one_sided=max(x[1] for x in qc),
             incomplete=sum(x[2] for x in qc),min_cell_volume=min(x[3] for x in qc),
             raw_density=across(groups,'density'),common_excess=across(groups,'excess_density'),
             drop_size={L:across(groups,'excess_density',L) for L in groups},
             cpu_s=sum(r['cpu_s'] for r in data),python=platform.python_version(),numpy=np.__version__,scipy=scipy.__version__)
    if len(paired)>1:
        x,y=np.array(paired).T
        out['L8_first_probe_exploratory']=dict(original=stat(x),corrected=stat(y),change=stat(y-x),pairs=paired)
    Path('multisize_summary.json').write_text(json.dumps(out,indent=1,allow_nan=False)+'\n')
if __name__=='__main__': score()
