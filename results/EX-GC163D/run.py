"""GC163D determinants. From results/EX-GC163D run python run.py.
Optional env SRC, P2D point to source and P2d directories."""
import os,sys,time,json,platform
from pathlib import Path
for k in ('OMP_NUM_THREADS','MKL_NUM_THREADS','OPENBLAS_NUM_THREADS'):
    os.environ[k]='5'
start=time.process_time()
import numpy as np, scipy, scipy.linalg as la
from threadpoolctl import threadpool_limits
sys.path.insert(0,str(Path(os.getenv('SRC','../../src')).resolve()))
from exgc159p2b_pilot import T,M,F,R,RX,straight
F.N.logmap=straight
ref={(r['L'],r['seed']):r for r in json.loads((Path(os.getenv('P2D','../EX-GC159/P2d'))/'records.json').read_text())}
out=Path('cache')
out.mkdir(exist_ok=True)
masses=[sign*m for sign in (1,-1) for m,c in R.PV]

def loglu(a):
    lu,_=la.lu_factor(a,overwrite_a=True,check_finite=False)
    return np.log(abs(lu.diagonal())).sum()

def evaluate(g,check):
    # Group equal spin components. K = [[W I2,D],[-D*,W I2]] (* adjoint).
    # D=[[P,Q],[-conj(Q),conj(P)]]. Use first row of its quaternion Schur block.
    assert np.max(abs(g.U-np.eye(4)))<1e-12
    K=g.operator(0.).tocsr()
    W=K[0::4,0::4].real.toarray()
    P=K[0::4,2::4].tocsr()
    Q=K[0::4,3::4].tocsr()
    assert np.max(abs(W-W.T))<1e-12
    assert abs(K[1::4,2::4]+Q.conj()).max()<1e-12
    values=[]; diffs=[]
    for m in masses:
        with threadpool_limits(limits=5,user_api='blas'):
            w=W.copy()
            w.flat[::len(w)+1]+=m*g.V
            lu,piv=la.lu_factor(w.T,overwrite_a=True,check_finite=False)
            base=2*np.log(abs(lu.diagonal())).sum()
            inv,info=la.lapack.dgetri(lu,piv,lwork=len(w)*64,overwrite_lu=True)
            assert info==0
            # Use fresh W since the LU factorization overwrites w.
            X=(P.T@inv.T).T
            Y=(Q.T@inv.T).T
            U=P.conj().T@X+Q.T@Y.conj()
            U+=W
            U.flat[::len(w)+1]+=m*g.V
            V=P.conj().T@Y-Q.T@X.conj()
            z=np.empty((2*len(w),2*len(w)),complex,order='F')
            n=len(w)
            z[:n,:n]=U; z[:n,n:]=V
            z[n:,:n]=-V.conj(); z[n:,n:]=U.conj()
            val=base+loglu(z)
            del X,Y,U,V,z
            if check:
                full=loglu(g.operator(m).toarray(order='F'))
                diffs.append(float(val-full))
            values.append(float(val))
    assert np.isfinite(values).all()
    return dict(logs=values,full_errors=diffs)

def job(L,s,arm):
    # A separately. B and C share the zero-strain reference.
    t=time.process_time()
    T.start=t
    r=ref[L,s]
    rng=np.random.default_rng(int(np.random.SeedSequence(r['seed_input']).generate_state(1)[0]))
    x=rng.random((rng.poisson(L**4),4))*L
    assert len(x)==r['N']
    mets=M.mets(L)
    flat=mets['cos1'](0.)
    xf=x if arm=='A' else T.relax(x,L,flat)
    cb=F.Combi(xf,flat,L)
    assert not cb.incomplete
    data=dict(L=L,seed=s,N=len(x),arm=arm,rows=[])
    todo=[(arm,0.)]+[(tag,e) for tag in ('A' if arm=='A' else 'BC')
                     for e in ([.001,-.001,.0005,-.0005] if s==0 and L==6 else [.001,-.001])]
    for tag,e in todo:
        met=mets['uni'](e) if e else flat
        pts=RX.aligned(T.relax(x,L,met),xf,L) if tag=='C' else xf
        g=F.Geo(cb,pts,met,risky=None if e else np.zeros(len(x),bool))
        err=abs(g.V.sum()/L**4-1)
        assert not g.incomplete and not g.onesided and min(g.V)>0 and err<1.e-7
        if e==0 and arm=='B':
            assert abs(min(g.V)-r['geometry'][0]['minV'])<1.e-7
        if L==6 and abs(e) in (0,.001):
            np.save(out/f'vol_{s}_{tag}_{round(e*1000)}.npy',g.V)
        res=evaluate(g, L==6 and s==0 and tag=='B' and not e)
        data['rows'].append(dict(tag=tag,e=e,error=err,minV=min(g.V),**res))
        print(L,s,tag,e,round(time.process_time()-start,1),res['full_errors'],flush=True)
        del g
    data['cpu']=time.process_time()-t
    return data

if __name__=='__main__':
    with threadpool_limits(limits=1,user_api='blas'):
        jobs=[(4,0)]+[(6,s) for s in range(6)]
        for L,s in jobs:
            for tag in 'AB':
                dest=out/f'L{L}_{s}_{tag}.json'
                if dest.exists(): continue
                if sum(json.loads(p.read_text())['cpu'] for p in out.glob('L*.json'))>7400: raise SystemExit('budget')
                dest.write_text(json.dumps(job(L,s,tag),allow_nan=False))
