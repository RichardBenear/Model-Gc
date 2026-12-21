"""Rebuild L4 frozen shape readout and finite-torus references from EX-GC163C.
--reuse uses recorded signed derivatives from the original addendum calculation."""
import sys,os,json
from pathlib import Path
sys.path.insert(0,os.getenv('SRC','../../src'))
sys.path.insert(0,os.getenv('ADIR','../EX-GC163A'))
import exgc159p2c_torus as torus
import gc163a as A
import numpy as np
from scipy.stats import t

def momentum(L,n):
    # Positive half-integer momenta, grouped by squared pair radii.
    f=np.bincount((2*np.arange(n)+1)**2).astype(float)
    g=f*np.arange(len(f))
    a=np.convolve(f,f)
    b=np.convolve(g,g)
    i=np.flatnonzero(a)
    c=(np.pi/L)**2
    x=c*i
    tot=0
    for j in range(0,len(x),80):
        ii=i[j:j+80]
        y=x[j:j+80,None]+x
        den=[y+m*m for m,w in torus.PV]
        R=.27*.72*1.35/np.prod(den,axis=0)
        tot+=np.sum(R*(c*ii[:,None]*a[ii,None]-4*c*c*b[ii,None]*sum(1/d for d in den))*a[i])
    return 32*tot

def stats(y):
    z=np.mean(y)
    w=t.ppf(.975,5)*np.std(y,ddof=1)/np.sqrt(6)
    return [z,z-w,z+w]

def run():
    old=json.loads((Path(os.getenv('ADIR','../EX-GC163A'))/'results.json').read_text())['rows']
    frozen=[r for r in json.loads((Path(os.getenv('CDIR','.'))/'records.json').read_text())['rows'] if r['h']==.001]
    prior=[.03649590416313852,.03511478779815192,.04457441513296552,.03629408734949079,.0312785239817289,.03665555111677924]
    rows=[]
    for s in range(6):
        if '--reuse' in sys.argv:
            signed=prior[s]
        else:
            rng=np.random.default_rng(int(np.random.SeedSequence([20261220,159,4,4,s]).generate_state(1)[0]))
            x=rng.random((rng.poisson(256),4))*4
            xf=A.generate(x,A.I,150,None)[0]
            p,m=[A.geometry(xf,e,0)['S'] for e in [.001,-.001]]
            d=(p-m)/.002
            assert abs(np.sqrt(np.mean((d*d).sum((1,2))))-frozen[s]['rms'])<1e-9
            signed=d[:,0,1].mean()
            assert abs(signed-prior[s])<1e-9
        rows.append([old[s]['fixed']['signed01'],signed,old[s]['relaxed']['signed01']])
    a,b,c=np.array(rows).T
    tables={L:dict(R20=torus.response(L,20)['total'],R32=torus.response(L,32)['total'],
                   momentum=[momentum(L,n) for n in (12,24,48)]) for L in (4,6,8)}
    result=dict(signed_ABC=rows,intervals={k:stats(v) for k,v in zip(['A','B','C','B-A','C-B'],[a,b,c,b-a,c-b])},continuum=tables)
    Path('addendum.json').write_text(json.dumps(result,indent=2)+'\n')
if __name__=='__main__': run()
