"""Replay all archived moves and check determinant ratios and disturbance with dense matrices."""
from exgc239_summary import rows,passes
from exgc239 import OUT, N, np, geometry, swap, operator, cdist, snapshot
worst=0.
for r in rows:
    s=r['seed']
    mode=r['mode']
    X,L,_=geometry(N,s,4)
    ref=L.toarray()<0
    D=cdist(X,X)
    A=ref.copy() if mode!='mixed' else swap(L,np.random.default_rng(239800+s)).toarray()<0
    K0=operator(A)
    moves=np.load(OUT/f'{mode}{s}.npz')['moves']
    assert len(moves)==2048
    for k,row in enumerate(moves,1):
        a,b,u,v=row[:4].astype(int)
        assert len(set((a,b,u,v)))==4 and A[a,b] and A[u,v] and not A[a,u] and not A[b,v]
        assert abs(D[a,u]+D[b,v]-row[5])<1e-10
        if k in [1,128,512,1024,2048]:
            K=operator(A)
        A[a,b]=A[b,a]=A[u,v]=A[v,u]=False
        A[a,u]=A[u,a]=A[b,v]=A[v,b]=True
        if k in [1,128,512,1024,2048]:
            J=operator(A)
            ratio=np.exp(np.linalg.slogdet(J)[1]-np.linalg.slogdet(K)[1])
            M=np.linalg.solve(K,J-K)
            square=(np.trace(M)**2+2*np.trace(M@M))/4
            worst=max(worst,abs(ratio-row[6]),abs(square-row[7]))
        if row[4]<0:
            assert mode=='stay' and row[6]>=1-1e-12
            A[a,b]=A[b,a]=A[u,v]=A[v,u]=True
            A[a,u]=A[u,a]=A[b,v]=A[v,b]=False
        if str(k) in r['snap']:
            test=snapshot(A,ref,D,np.quantile(D[ref],.95))
            for name,t in test.items():
                assert np.allclose(t,r['snap'][str(k)][name])
assert worst<1e-9
print(len(rows),'paths verified, worst absolute matrix error',worst)
