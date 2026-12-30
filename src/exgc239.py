"""EX-GC239. Run python src/exgc239.py at repository root. NumPy, SciPy."""
from exgc236_controls import geometry
from exgc236_transfer import swap
from exgc236 import np, json, time, Path
from scipy.spatial.distance import cdist
from scipy.sparse.csgraph import shortest_path
from scipy.stats import spearmanr

OUT=Path(__file__).resolve().parents[1]/'results/EX-GC239'
OUT.mkdir(exist_ok=True)
N=256
tri=np.triu_indices(N,1)
def operator(A):
    return np.diag(A.sum(1))-A+1/N

def snapshot(A,ref,D,cut):
    m=A.sum()
    deg=A.sum(1)
    assert np.array_equal(deg,ref.sum(1))
    assert np.array_equal(A,A.T) and not A.diagonal().any()
    hops=shortest_path(A,unweighted=True,directed=False)[tri]
    assert np.isfinite(hops).all()
    v=deg**-.5
    gap=1-np.linalg.eigvalsh(A*np.outer(v,v))[-2]
    B=A.astype(float)
    return dict(length=float(np.sqrt(np.mean(D[A]**2))),tail=float(np.mean(D[A]>cut)),
        overlap=float(ref[A].mean()),gap=float(gap),rank=float(spearmanr(D[tri],hops).statistic),
        hops=float(hops.mean()),diameter=int(hops.max()),clustering=float(((B@B)*B).sum()/(deg@(deg-1))),
        balls=[float(1+(hops<=i).sum()*2/N) for i in range(1,5)])

def run(seed,mode,X,L,old):
    D=cdist(X,X)
    ref=L.toarray()<0
    cut=np.quantile(D[ref],.95)
    A=ref.copy() if mode!='mixed' else swap(L,np.random.default_rng(239800+seed)).toarray()<0
    e=np.argwhere(np.triu(A))
    m=len(e)
    # One directed copy of each orientation indexed by slot and slot + m.
    left,right=np.concatenate((e,e[:,::-1])).T.copy()
    rng=np.random.default_rng(239000+seed)
    slots=rng.integers(m,size=2048)
    if mode!='mixed':
        a,b=old['a'],old['b']
        slots[0]=np.flatnonzero((left==a)&(right==b))[0]%m
    tie=np.random.default_rng(239100+seed)
    G=np.linalg.inv(operator(A))
    initial=G.copy()
    report=dict(seed=seed,mode=mode,edges=m,snap={0:snapshot(A,ref,D,cut)},inverseError=0.,excluded=0)
    moves=[]
    for step,l in enumerate(slots,1):
        a,b=left[l],right[l]
        mask=~(A[a,left]|A[b,right]|(left==a)|(right==b))
        # a-b is an edge, so shared endpoints left=b or right=a were excluded too.
        ids=np.flatnonzero(mask)
        u,v=left[ids],right[ids]
        diag=G.diagonal()
        xx=G[a,a]+diag[v]-2*G[a,v]
        yy=G[b,b]+diag[u]-2*G[b,u]
        xy=G[a,b]-G[a,u]-G[b,v]+G[v,u]
        ratio=(1+xy)**2-xx*yy
        valid=ratio>1e-9
        report['excluded']+=int((~valid).sum())
        assert valid.any() and ratio.min()>-1e-7
        if mode=='memory':
            diag=initial.diagonal()
            mx=diag[a]+diag[v]-2*initial[a,v]
            my=diag[b]+diag[u]-2*initial[b,u]
            mc=initial[a,b]-initial[a,u]-initial[b,v]+initial[v,u]
            score=mx*my+2*mc**2
        else:
            score=ratio if mode in ('free','stay') else xx*yy+2*xy**2
        choices=valid if mode=='random' else valid&(score<=score[valid].min()+1e-13)
        k=tie.choice(np.flatnonzero(choices))
        # Selection is complete. Coordinates enter only here.
        lengths=D[a,u]+D[b,v]
        percentile=100*((lengths[valid]<lengths[k]).sum()+.5*(lengths[valid]==lengths[k]).sum())/valid.sum()
        if step==1:
            report['first']=dict(count=int(valid.sum()),percentile=percentile,length=lengths[k],
                shortest=lengths[valid].min(),longest=lengths[valid].max(),ratio=ratio[k])
            if mode!='mixed':
                assert valid.sum()==old['switch']['lower'][2]
        u,v=left[ids[k]],right[ids[k]]
        idx=ids[k]%m
        moves.append([a,b,u,v,percentile,lengths[k],ratio[k],xx[k]*yy[k]+2*xy[k]**2])
        if mode=='stay' and ratio[k]>=1-1e-12:
            moves[-1][4]=-1.
            if step in (128,512,1024,2048):
                report['snap'][step]=snapshot(A,ref,D,cut)
            continue
        U=G[:,[a,b]]-G[:,[v,u]]
        T=np.array([[-yy[k],1+xy[k]],[1+xy[k],-xx[k]]])/ratio[k]
        G-= (U@T)@U.T
        A[a,b]=A[b,a]=A[u,v]=A[v,u]=False
        A[a,u]=A[u,a]=A[b,v]=A[v,b]=True
        left[l],right[l],left[l+m],right[l+m]=a,u,u,a
        left[idx],right[idx],left[idx+m],right[idx+m]=b,v,v,b
        if step%128==0:
            direct=np.linalg.inv(operator(A))
            report['inverseError']=max(report['inverseError'],float(abs(G-direct).max()))
            assert report['inverseError']<1e-8
            G=direct
            assert A[left,right].all() and len(np.unique(left*N+right))==2*m
        if step in (128,512,1024,2048):
            report['snap'][step]=snapshot(A,ref,D,cut)
    arr=np.array(moves)
    np.savez_compressed(OUT/f'{mode}{seed}.npz',moves=arr)
    if mode in ('stay','memory'):
        report['accepted']=int((arr[:,4]>=0).sum())
    report['pct']=float(np.median(arr[arr[:,4]>=0,4]))
    report['repeated']=len(arr)-len(set(tuple(sorted(row[:4])) for row in arr))
    print(mode,seed,round(report['pct'],2),round(report['snap'][2048]['rank'],3),flush=True)
    return report

if __name__=='__main__':
    t=time.process_time()
    old=json.loads((OUT.parent/'EX-GC238/scores.json').read_text())['graphs']
    import sys
    controls='--controls' in sys.argv
    rows=[]
    for seed in range(8):
        X,L,_=geometry(N,seed,4)
        for mode in (('stay','memory') if controls else ('quiet','free','random','mixed')):
            rows.append(run(seed,mode,X,L,old[seed]))
        (OUT/('controls.json' if controls else 'scores.json')).write_text(json.dumps(rows,indent=2,allow_nan=False)+'\n')
    print('CPU seconds',time.process_time()-t)
