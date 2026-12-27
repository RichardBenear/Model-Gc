"""EX-GC212. Run from repo root with Python, NumPy and SciPy."""
import os
os.environ["OPENBLAS_NUM_THREADS"] = os.environ["MKL_NUM_THREADS"] = "1"
from pathlib import Path
from itertools import combinations
import json
import numpy as np
from scipy.spatial import Delaunay
from scipy.sparse import coo_matrix
from scipy.sparse.linalg import eigsh

ROOT = Path(__file__).resolve().parents[1]/"results/EX-GC212"
I = np.eye(6)
S = np.roll(I, 1, axis=0)
S[0,5] = -1
B = np.linalg.matrix_power(S,3)
F = np.column_stack([np.linalg.matrix_power(S,-j)[:,0] for j in range(6)])
assert np.array_equal(F@S@F,S.T)


def sample(n,seed):
    rng = np.random.default_rng(212000+100*n+seed)
    xy = rng.random((n,2))
    edges = sorted({tuple(sorted(p)) for tri in Delaunay(xy).simplices
                    for p in combinations(map(int,tri),2)})
    eps = rng.uniform(-.4,.4,n)
    t = rng.uniform(.7,1.3,n)
    links = [(i,j,rng.uniform(.15,.55),int(rng.integers(6))) for i,j in edges]
    triple = rng.uniform(-.25,.25,(n,3))
    full = rng.uniform(-.25,.25,(n,6))
    # Kruskal in lexicographic order. Keep each edge outside the tree.
    labels = np.arange(n)
    chords = []
    for h,(i,j,_,_) in enumerate(links):
        if labels[i]==labels[j]:
            chords.append(h)
        else:
            labels[labels==labels[j]] = labels[i]
    assert len(chords)==len(edges)-n+1
    return dict(n=n,seed=seed,eps=eps.tolist(),t=t.tolist(),links=links,
                triple=triple.tolist(),full=full.tolist(),chord=chords[0])


def build(g,mode,reflect=False):
    n = g["n"]
    H = np.zeros((6*n,6*n))
    for i,(e,t) in enumerate(zip(g["eps"],g["t"])):
        a = slice(6*i,6*i+6)
        H[a,a] = e*I-t*(S+S.T)
    if mode!="A":
        H.flat[::6*n+1] += np.tile(g["triple"],(1,2)).ravel() if mode=="B" else np.ravel(g["full"])
    for h,(i,j,w,k) in enumerate(g["links"]):
        a,b = slice(6*i,6*i+6),slice(6*j,6*j+6)
        block = -w*np.linalg.matrix_power(S,k)
        if reflect and h==g["chord"]:
            block = block@F
        H[a,b],H[b,a] = block,block.T
    return H


def measure(H,J,R):
    e,U = np.linalg.eigh(H)
    m = len(e)//2
    gap = e[m]-e[m-1]
    P = U[:,m-1:m+1]
    # A real filled core contributes zero trace to this imaginary current.
    cur = np.linalg.eigvalsh(1j*(P.T@J@P)).tolist() if gap<1e-9 else None
    return dict(gap=float(gap),pair_error=float(max(e[1::2]-e[::2])),
                isolation=float(min(e[m-1]-e[m-2],e[m+1]-e[m])),
                comm=float(abs(H@R-R@H).max()),currents=cur,
                one_body_levels=e.tolist())


def triangle(g):
    a = {k:g[k][:3] for k in ("eps","t","triple","full")}
    # Reuse existing edges and assign missing ones from a separate seeded stream.
    edges = {(i,j):(w,k) for i,j,w,k in g["links"]}
    rng = np.random.default_rng(212)
    a["links"] = [(i,j,*edges.get((i,j),(rng.uniform(.15,.55),int(rng.integers(6)))))
                  for i,j in combinations(range(3),2)]
    return dict(a,n=3)


def many(g,mode):
    H = build(g,mode)
    occ = list(combinations(range(18),3))
    ids = {v:i for i,v in enumerate(occ)}
    row,col,val = [],[],[]
    for i,v in enumerate(occ):
        row.append(i); col.append(i)
        val.append(sum(x//6*6+(x+1)%6 in v for x in v))
        for x in v:
            for y in np.flatnonzero(H[:,x]):
                if y!=x and y in v:
                    continue
                sign = (-1)**sum(min(x,y)<p<max(x,y) for p in v)
                row.append(ids[tuple(sorted((set(v)-{x})|{y}))])
                col.append(i); val.append(sign*H[y,x])
    M = coo_matrix((val,(row,col)),shape=(len(occ),)*2).tocsr()
    assert (M-M.T).nnz==0
    e,U = eigsh(M,k=4,which="SA",ncv=48,tol=1e-13,v0=np.random.default_rng(212).normal(size=len(occ)))
    return dict(levels=e.tolist(),gap=float(e[1]-e[0]),
                residual=float(max(np.linalg.norm(M@U-U*e,axis=0))))


def main():
    ROOT.mkdir(exist_ok=True)
    rows = []
    for n in (9,17,33):
        R = np.kron(np.eye(n),B)
        O = np.kron(np.diag(np.arange(n)%2),F)+np.kron(np.diag(1-np.arange(n)%2),I)
        for seed in range(12):
            g = sample(n,seed)
            J = np.kron(np.diag(g["t"]),(S.T-S)/6)
            H = build(g,"B")
            T = np.kron(np.eye(n),S)
            a = measure(build(g,"A"),J,R)
            b = measure(H,J,R)
            f = measure(O@H@O.T,O@J@O.T,O@R@O.T)
            r = dict(graph=g,A=a,B=b,frames=f,broken_shift=float(abs(H@T-T@H).max()),
                     reflected=measure(build(g,"B",True),J,R),full=measure(build(g,"full"),J,R))
            rows.append(r)
            if n==9 and seed==0:
                H[0,0]+=.1
                d = [measure(H,J,R)]
                H[3,3]+=.1
                d.append(measure(H,J,R))
                tri = triangle(g)
                inter = {m:many(tri,m) for m in ("B","full")}
    out = dict(rows=rows,defects=d,triangle=tri,interactions=inter)
    (ROOT/"observations.json").write_text(json.dumps(out,indent=1)+"\n")
    print(inter,[q["gap"] for q in d])
    for key in ("A","B","frames","reflected","full"):
        print(key, max(r[key]["pair_error"] for r in rows),min(r[key]["gap"] for r in rows),
              min(r[key]["isolation"] for r in rows),min([r[key]["currents"][1] for r in rows if r[key]["currents"]] or [None]))


if __name__=="__main__":
    main()
