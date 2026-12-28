"""Independent GC213 checks: ambient rotations, minors, all-edge equations."""
import os
os.environ["OPENBLAS_NUM_THREADS"] = os.environ["MKL_NUM_THREADS"] = "1"
import json
from pathlib import Path
from itertools import combinations
import numpy as np
from scipy.spatial import ConvexHull
from scipy.linalg import block_diag


P = Path(__file__).resolve().parents[1]/"results/EX-GC213"


def power(U,k):
    sets = list(combinations(range(len(U)),k))
    return np.array([[np.linalg.det(U[np.ix_(i,j)]) for j in sets] for i in sets])


def all_edges(n,E,U,onsite=None):
    d = U.shape[1]
    pairs = list(combinations(range(d),2))
    k = len(pairs)
    basis = np.zeros((k,d,d))
    for h,(a,b) in enumerate(pairs):
        basis[h,a,b],basis[h,b,a] = 1,-1
    A = np.zeros((len(E)+n,d*d,n,k))
    for h,((i,j),u) in enumerate(zip(E,U)):
        A[h,:,i] = (basis@u).reshape(k,-1).T
        A[h,:,j] = -(u@basis).reshape(k,-1).T
    if onsite is not None:
        for i in range(n):
            A[len(E)+i,:,i] = (basis@onsite-onsite@basis).reshape(k,-1).T
    s = np.linalg.svd(A.reshape(-1,n*k),compute_uv=False)
    return int(sum(s<1e-9))


def check(d):
    n = 16
    x = np.random.default_rng(213000+10000*d+100*n).normal(size=(n,d+1))
    x /= np.linalg.norm(x,axis=1)[:,None]
    E = sorted({tuple(sorted(map(int,p))) for s in ConvexHull(x).simplices for p in combinations(s,2)})
    rng = np.random.default_rng(33213)
    frames = []
    for v in x:
        Q = np.linalg.qr(np.column_stack([v,rng.normal(size=(d+1,d))]))[0]
        Q[:,0] = v
        Q[:,-1] *= np.sign(np.linalg.det(Q))
        frames.append(Q[:,1:])
    U = []
    for i,j in E:
        a,b = x[i],x[j]
        K = np.outer(a,b)-np.outer(b,a)
        R = np.eye(d+1)+K+K@K/(1+a@b)
        U.append(frames[i].T@R@frames[j])
    U = np.stack(U)
    maps = {"vector":U}
    res = {}
    if d==4:
        maps["area"] = np.stack([power(u,2) for u in U])
        maps["odd"] = np.stack([block_diag(u,power(u,3)) for u in U])
        star = np.fliplr(np.eye(4))@np.diag([1,-1,1,-1])
        B = np.block([[np.zeros((4,4)),-star.T],[star,np.zeros((4,4))]])
        split = np.diag([0.]*4+[.03]*4)
        res["star_error"] = float(abs(B@maps["odd"]-maps["odd"]@B).max())
        res["split"] = all_edges(n,E,maps["odd"],split)
        assert res["star_error"]<1e-10 and res["split"]==0
    ref = next(r for r in json.loads((P/"results.json").read_text())["spheres"]
               if r["d"]==d and r["n"]==n and r["seed"]==0)
    for key,V in maps.items():
        k = V.shape[1]
        H = np.kron(np.diag(.1*x[:,0]),np.eye(k))
        for (i,j),u in zip(E,V):
            a = np.r_[i*k:(i+1)*k,j*k:(j+1)*k]
            D = np.hstack([np.eye(k),-u])
            H[np.ix_(a,a)] += D.T@D
        spec = np.linalg.eigvalsh(H)
        diff = float(abs(max(np.diff(spec)[::2])-ref[key]["gap"]))
        count = all_edges(n,E,V)
        assert diff<1e-9 and count==ref[key]["nullities"][1]
        res[key] = dict(nullity=count,gap_difference=diff)
    return res


if __name__=="__main__":
    result = {d:check(d) for d in (2,4)}
    print(result)
    (P/"recompute.json").write_text(json.dumps(result,indent=2)+"\n")
