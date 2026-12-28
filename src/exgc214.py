"""EX-GC214. python src/exgc214.py. No external files required."""
import os
os.environ["OPENBLAS_NUM_THREADS"] = os.environ["MKL_NUM_THREADS"] = "1"
from pathlib import Path
from itertools import combinations
import json
import numpy as np
from scipy.spatial import HalfspaceIntersection, ConvexHull

OUT = Path(__file__).resolve().parents[1]/"results/EX-GC214"


def clipped(X):
    # q in cell i iff 2 (xj-xi).q <= |xj|²-|xi|², plus cube walls.
    n = len(X)
    sq = (X*X).sum(1)
    walls = np.column_stack((np.vstack((np.eye(4),-np.eye(4))),np.r_[-np.ones(4),np.zeros(4)]))
    volumes,weights = [],[{},{}]
    for i,p in enumerate(X):
        ids = np.delete(np.arange(n),i)
        cuts = np.column_stack((2*(X[ids]-p),sq[i]-sq[ids]))
        h = HalfspaceIntersection(np.vstack((cuts,walls)),p)
        vertices = h.intersections
        volumes.append(ConvexHull(vertices).volume)
        faces = {}
        for idx,planes in enumerate(h.dual_facets):
            other = sorted(int(ids[k]) for k in planes if k<n-1 and ids[k]>i)
            for size in (1,2):
                for js in combinations(other,size):
                    faces.setdefault(js,[]).append(idx)
        for js,indices in faces.items():
            A = X[list(js)]-p
            k = len(js)
            _,s,V = np.linalg.svd(A)
            primal = np.prod(s)/k  # k! = k for edges and triangles
            coords = (vertices[indices]-p)@V[k:].T
            dual = ConvexHull(coords).volume
            weights[k-1][(i,)+js] = float(dual/primal)
    return volumes,weights


def record(X):
    n = len(X)
    vol,(we,wt) = clipped(X)
    E,F = sorted(we),sorted(wt)
    m,f = len(E),len(F)
    W = np.array([we[a] for a in E])
    V = np.array([wt[a] for a in F])
    assert min(W)>0 and min(V)>0
    D0 = np.zeros((m,n))
    D1 = np.zeros((f,m))
    lookup = {e:i for i,e in enumerate(E)}
    for a,(i,j) in enumerate(E):
        D0[a,i],D0[a,j] = -1,1
    for a,(i,j,k) in enumerate(F):
        D1[a,[lookup[i,j],lookup[j,k],lookup[i,k]]] = [1,1,-1]
    # Whiten integral coordinates separately for primal and dual energies.
    sqrt = np.sqrt
    K = (D1.T*V)@D1
    A = K/sqrt(W[:,None]*W[None,:])
    dual_derivative = D1.T
    dual_adjoint = V[:,None]*dual_derivative.T/W
    H = (dual_adjoint.T/V)@dual_adjoint
    B = sqrt(W)[:,None]*H*sqrt(W)
    # Gauge directions in whitened primal coordinates are sqrt(W) D0.
    Q = np.linalg.qr(sqrt(W[:,None])*D0[:,:-1],mode="complete")[0][:,n-1:]
    r = Q.shape[1]
    L,R = Q.T@A@Q,Q.T@B@Q
    a,b = np.linalg.eigvalsh(L),np.linalg.eigvalsh(R)
    scale = a[-1]
    # In whitened coordinates the two pieces of star are reciprocal.
    u = sqrt(1/W)*W/sqrt(W)
    v = sqrt(W)/W/sqrt(1/W)
    P = np.vstack((Q,Q))/sqrt(2)
    JP = np.vstack((-v[:,None]*Q,u[:,None]*Q))/sqrt(2)
    gap = np.diff(a)/scale
    near = np.minimum(np.r_[1,gap],np.r_[gap,1])
    eigen = np.linalg.eigvalsh((L+R)*.5)
    err = lambda z: float(abs(z).max())
    checks = dict(volume_error=abs(float(sum(vol))-1),boundary_error=err(D1@D0),
                  rank0=int(np.linalg.matrix_rank(D0,tol=1e-8)),
                  rank1=int(np.linalg.matrix_rank(D1,tol=1e-8)),
                  star_error=max(err(u*v-1),err(u*u-1),err(v*v-1)),
                  overlap=err(P.T@JP),metric_error=err(P.T@P-np.eye(r)),
                  dual_error=err(A-B)/err(A),pair_error=err(a-b)/scale,
                  single_error=err(eigen-a)/scale,simple=int(sum(near>1e-7)),
                  best_isolation=float(max(near)),minimum_gap=float(min(gap)))
    c = checks
    scores = [c["volume_error"]<1e-9 and c["boundary_error"]==0 and
              c["rank0"]==n-1 and c["rank1"]==r,
              max(c[k] for k in ("star_error","overlap","metric_error"))<1e-10,
              max(c[k] for k in ("dual_error","pair_error","single_error"))<1e-9 and c["simple"]>0]
    return dict(n=n,E=m,F=f,r=r,checks=c,scores=scores,edges=E,triangles=F,
                W=W.tolist(),V=V.tolist(),spectrum=a.tolist())


def main():
    rows = []
    for n in (12,20,32):
        for s in range(8):
            seed = 214000+100*n+s
            row = record(np.random.default_rng(seed).random((n,4)))
            rows.append(dict(seed=seed,**row))
    OUT.mkdir(exist_ok=True)
    (OUT/"results.json").write_text(json.dumps(rows,separators=(",",":"))+"\n")
    print("passes",np.sum([r["scores"] for r in rows],axis=0))
    for k in rows[0]["checks"]:
        v = [r["checks"][k] for r in rows]
        print(k,min(v),max(v))
    for n in (12,20,32):
        print(n,[r["r"] for r in rows if r["n"]==n])


if __name__=="__main__":
    main()
