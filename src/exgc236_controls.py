"""Post hoc checks for EX-GC236. python src/exgc236_controls.py"""
from exgc236 import *
from scipy.spatial import Delaunay,HalfspaceIntersection

def geometry(n,s,d):
    rng=np.random.default_rng(217000+10*n+s)
    side=n**(1/d)
    X=rng.random((n,d))*side
    eps=rng.uniform(-.5,.5,n)
    eps-=eps.mean()
    if d==4:
        L,_,_,ref,*_=graph(n,s)
        assert np.array_equal(ref,eps)
        return X,L,eps
    # Same clipping as GC217 in a box with unit mean density.
    ptr,idx=Delaunay(X).vertex_neighbor_vertices
    walls=np.column_stack([np.vstack([np.eye(d),-np.eye(d)]),np.r_[-side*np.ones(d),np.zeros(d)]])
    sq=(X*X).sum(1)
    A=np.zeros((n,n))
    for i,p in enumerate(X):
        js=idx[ptr[i]:ptr[i+1]]
        cuts=np.column_stack([2*(X[js]-p),sq[i]-sq[js]])
        h=HalfspaceIntersection(np.vstack([cuts,walls]),p)
        active=np.array(h.dual_vertices)
        A[i,js[active[active<len(js)]]]=1
    assert np.array_equal(A,A.T)
    from scipy.sparse import csr_matrix
    deg=A.sum(1)
    return X,csr_matrix((np.diag(deg)-A)/deg.mean()),eps

def normalized(A):
    v=A.sum(1)**-.5
    w,U=np.linalg.eigh(A*np.outer(v,v))
    w=w[::-1][1:10]
    U=U[:,::-1][:,1:9]*v[:,None]
    return int(np.argmax(-np.diff(w)))+1,w,U

def diagnostic(n,s,d):
    X,L,eps=geometry(n,s,d)
    rng=np.random.default_rng(236000+n*10+s)
    P=rng.uniform(-.05,.05,(n,2048))
    ix=rng.permutation(n)
    flow=evolve(L,eps,P,.025)
    next(flow)
    phi,_=next(flow)
    R=np.corrcoef(phi[ix])
    near,base=decode(R)
    A=np.zeros_like(R)
    A[np.arange(n)[:,None],near]=1
    inferred=normalized(np.maximum(A,A.T))
    X=X[ix]
    adj=(L.toarray()<0)[ix][:,ix]
    oracle=normalized(adj)
    row=dict(n=n,s=s,d=d)
    for name,emb in zip(['raw','contacts','oracle'],[base,inferred,oracle]):
        r=score((near,emb),X,adj)
        row[name]=dict(dim=r['dim'],rho=r['rho'],rho4=r['rho4'],stress=r['stress'])
    print(n,s,d,*[(row[k]['dim'],round(row[k]['rho'],3)) for k in ('raw','contacts','oracle')],flush=True)
    return row

if __name__=='__main__':
    start=time.process_time()
    rows=[diagnostic(n,s,4) for n in [128,256] for s in range(4)]
    rows.extend(diagnostic(128,s,d) for d in [2,3,5] for s in range(2))
    (OUT/'diagnostic.json').write_text(json.dumps(rows,indent=2,allow_nan=False)+'\n')
    print('CPU seconds',time.process_time()-start)
