"""EX-GC236 separate exploratory test on new seeds."""
from exgc236_controls import geometry, normalized
from exgc236 import OUT, np, time, json, evolve, decode, score
from scipy.sparse import csr_matrix

def swap(L,rng):
    a=L.toarray()<0
    edges=np.argwhere(np.triu(a))
    accepted=0
    while accepted<5*len(edges):
        p,q=rng.integers(len(edges),size=2)
        i,j=edges[p]
        k,l=edges[q]
        if rng.random()<.5:
            k,l=l,k
        if len({i,j,k,l})<4 or a[i,l] or a[j,k]:
            continue
        a[i,j]=a[j,i]=a[k,l]=a[l,k]=False
        a[i,l]=a[l,i]=a[j,k]=a[k,j]=True
        edges[p]=i,l
        edges[q]=k,j
        accepted+=1
    deg=a.sum(1)
    assert np.array_equal(deg,(L.toarray()<0).sum(1))
    return csr_matrix((np.diag(deg)-a)/deg.mean())

def test(n,s):
    X,L,eps=geometry(n,s,4)
    rng=np.random.default_rng(236000+n*10+s)
    P=rng.uniform(-.05,.05,(n,2048))
    ix=rng.permutation(n)
    row=dict(n=n,s=s)
    for key,M in [('original',L),('scrambled',swap(L,rng))]:
        steps=evolve(M,eps,P,.025)
        next(steps)
        phi,err=next(steps)
        near,raw=decode(np.corrcoef(phi[ix]))
        A=np.zeros((n,n))
        A[np.arange(n)[:,None],near]=1
        norm=normalized(np.maximum(A,A.T))
        adj=(M.toarray()<0)[ix][:,ix]
        row[key]=dict(drift=err,raw=score((near,raw),X[ix],adj),
                      normalized=score((near,norm),X[ix],adj))
    return row

if __name__=='__main__':
    start=time.process_time()
    results=[test(n,s) for n in [128,256] for s in range(4,8)]
    (OUT/'transfer.json').write_text(json.dumps(results,indent=2,allow_nan=False)+'\n')
    print('CPU seconds',time.process_time()-start)
