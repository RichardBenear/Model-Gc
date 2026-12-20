"""P5 scorer. Run in the output directory. Rescores from records.json if present."""
import json,csv,math
from pathlib import Path
import numpy as np
from scipy.stats import t

def rms(x): return float(np.sqrt(np.mean(np.square(x))))
def stat(x):
    m=float(np.mean(x)); n=len(x)
    if n<2: return dict(n=n,mean=m,rms=rms(x))
    se=float(np.std(x,ddof=1)/np.sqrt(n)); d=float(t.ppf(.975,n-1)*se)
    return dict(n=n,mean=m,se=se,ci=[m-d,m+d],rms=rms(x))

def one(r,field):
    h=r['h']; L=r['L']; n=2*L; cases=r['cases']
    def combo(terms):
        return math.fsum(w*math.fsum(c*cases[key][field][j] for c,key in terms) for j,(_,w) in enumerate(r['PV']))
    def diag(p): return combo([(1,p+'1'),(1,p+'-1'),(-2,'flat')])/h**2
    def mixed(p): return combo([(a*b,f'{p}_{a}_{b}') for a in [-1,1] for b in [-1,1]])/(4*h*h)
    out=dict(L=L,job=r['job'],seed=r['seed'],N=r['N'],field=field,uu=diag('u'))
    ids=[0,4] if r['job']>=6 else list(range(n))
    out['ub']=[mixed(f'm{i}') for i in ids]
    out['bb']=[diag(f'b{i}_') for i in ids]
    out['projected']=[x-2*y/n+out['uu']/n**2 for x,y in zip(out['bb'],out['ub'])]
    out['gap']={str(i/2-1.5):mixed(f'gap{i}') for i in range(4,L+1)}
    if len(ids)==n:
        out['identity_error']=sum(out['ub'])-out['uu']
    return out

def block(g,m,field):
    a=np.array([r[field] for r in g])
    b=sum(np.roll(a,-j,axis=1) for j in range(m))/m
    return dict(rms=rms(b),centered=rms(b-a.mean(axis=1,keepdims=True)),per_set=[rms(x) for x in b])

def main():
    datafile=Path('records.json')
    data=json.loads(datafile.read_text()) if datafile.exists() else [json.loads(x.read_text()) for x in sorted(Path('.').glob('L*_s*.json'))]
    out={}; rows=[]; loc=[]
    for field in ['log','scaled']:
        results=[one(r,field) for r in data]
        rows+=results
        summary={}
        for L in [4,5]:
            n=2*L
            g=[r for r in results if r['L']==L and r['job']<6]
            if not g: continue
            z=np.arange(10000)*L/10000
            a=np.array([(z-.5*j+.75)%L for j in range(n)])
            w=np.pi*a/1.5
            f=np.where(a<1.5,32*np.sin(w)**6/(30-3*np.cos(6*w)),0.)
            err=float(abs(f.sum(axis=0)-1).max())
            assert err<1e-12
            b={k:{str(m):block(g,m,k) for m in (1,2,4,n)} for k in ['ub','bb','projected']}
            summary[L]=dict(n=len(g),profile_error=err,blocks=b,identity_max=max(abs(r['identity_error']) for r in g),
                spatial_means={k:stat([np.mean(r[k]) for r in g]) for k in ['ub','bb','projected']},
                gap={k:stat([r['gap'][k] for r in g]) for k in g[0]['gap']})
            for r in g:
                for j in range(n):
                    loc.append([field,L,r['seed'],j/2,r['uu'],r['ub'][j],r['bb'][j],r['projected'][j]])
        ref=next(r for r in results if r['L']==4 and r['job']==0)
        for r in results:
            if r['job']>=6:
                summary['control'+str(r['job'])]={k:[r[k][i]-ref[k][j] for i,j in enumerate([0,4])] for k in ['ub','bb']}
                summary['control'+str(r['job'])]['gap_diff']=r['gap']['0.5']-ref['gap']['0.5']
        out[field]=summary
    out['checks']=dict(cpu_s=sum(r['cpu_s'] for r in data),max_vol_error=max(abs(c['volume']/r['L']**4-1) for r in data for c in r['cases'].values()),
        max_one=max(c['one'] for r in data for c in r['cases'].values()),configs=sum(len(r['cases']) for r in data),
        geodesic_max=max(max(r['check']['tangent'],r['check']['endpoint']) for r in data))
    with open('locations.csv','w',newline='') as f:
        w=csv.writer(f);w.writerow(['volumes','L','seed','center','uniform','uniform_band','band_self','projected_self']); w.writerows(loc)
    for name,obj in [('records',data),('responses',rows),('summary',out)]:
        Path(name+'.json').write_text(json.dumps(obj,indent=1,allow_nan=False)+'\n')
if __name__=='__main__': main()
