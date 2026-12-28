"""EX-GC213: tree reduction of parallel skew operators. Python + NumPy/SciPy."""
import os
os.environ["OPENBLAS_NUM_THREADS"] = os.environ["MKL_NUM_THREADS"] = "1"
from itertools import combinations
from pathlib import Path
import json
import numpy as np
from scipy.spatial import ConvexHull, Delaunay
import exgc174t as old

OUT = Path(__file__).resolve().parents[1]/"results/EX-GC213"


def skew(d):
    a,b = np.triu_indices(d,1)
    x = np.zeros((len(a),d,d))
    x[np.arange(len(a)),a,b] = 1
    return x-x.transpose(0,2,1)


def measure(n,edges,U,B=None,onsite=None):
    # U[e] carries coordinates at j back to i.
    d = U.shape[1]
    adj = [[] for _ in range(n)]
    for (i,j),u in zip(edges,U):
        adj[i].append((j,u.T))
        adj[j].append((i,u))
    G = np.zeros((n,d,d))
    G[0] = np.eye(d)
    seen,queue = {0},[0]
    for i in queue:
        for j,u in adj[i]:
            if j not in seen:
                seen.add(j)
                queue.append(j)
                G[j] = u@G[i]
    assert len(seen)==n
    i,j = np.array(edges).T
    loops = G[i].transpose(0,2,1)@U@G[j]
    if onsite is not None:
        loops = np.concatenate((loops,G.transpose(0,2,1)@onsite@G))
    X = skew(d)
    C = (loops[:,None]@X-X@loops[:,None]).transpose(0,2,3,1).reshape(-1,len(X))
    s = np.linalg.svd(C,compute_uv=False)
    r = dict(nullities=[int((s<tol).sum()) for tol in (1e-6,1e-8,1e-10)],
             singular_values=s.tolist())
    if B is not None:
        P = G@B@G.transpose(0,2,1) if B.ndim==2 else B
        r["error"] = float(max(abs(P@P+np.eye(d)).max(),abs(P+P.transpose(0,2,1)).max(),
                               abs(P[i]@U-U@P[j]).max()))
    return r


def flat(n):
    x = np.random.default_rng(17420261223).uniform(size=(n,4))
    tri = Delaunay(x)
    cells = tri.simplices
    E = old.edges_of(tri)
    order = old.ranks(old.faces(x,cells))
    def rho(p):
        return old.Q.T@np.eye(5)[p]@old.Q
    U = np.stack([rho(old.shared(cells[i],cells[j])) for i,j in E])
    V = np.stack([rho(old.rankperm(order[i],order[j])) for i,j in E])
    M = np.stack([rho(p) for p in order])
    assert abs(V-M[np.array(E)[:,0]].transpose(0,2,1)@M[np.array(E)[:,1]]).max()<1e-12
    ranks = []
    for i,j in E:
        a,b = np.flatnonzero(tri.neighbors[i]==j)[0],np.flatnonzero(tri.neighbors[j]==i)[0]
        ranks.append(np.linalg.matrix_rank(np.outer(old.Q[a],old.Q[b]),tol=1e-12))
    local = M.transpose(0,2,1)@np.diag([1,2,3,4])@M
    return dict(n=n,cells=len(cells),edges=len(E),contact_ranks=sorted(set(map(int,ranks))),
                shared=measure(len(cells),E,U),
                ranked=measure(len(cells),E,V,np.kron([[0.,-1],[1,0]],np.eye(2))),
                split=measure(len(cells),E,V,onsite=local))


def sphere(d,n,seed):
    x = np.random.default_rng(213000+10000*d+100*n+seed).normal(size=(n,d+1))
    x /= np.linalg.norm(x,axis=1)[:,None]
    E = sorted({tuple(p) for s in ConvexHull(x).simplices for p in combinations(sorted(map(int,s)),2)})
    i,j = np.array(E).T
    T = np.linalg.svd(x[:,None,:])[2][:,1:]
    T[:,0] *= np.sign(np.linalg.det(np.concatenate([x[:,None,:],T],axis=1)))[:,None]
    a = (T[i]@x[j,:,None])
    b = (T[j]@x[i,:,None])
    U = T[i]@T[j].transpose(0,2,1)-a@b.transpose(0,2,1)/(1+(x[i]*x[j]).sum(1))[:,None,None]
    assert abs(np.linalg.det(U)-1).max()<1e-10
    return x,E,U


def pair_gap(x,E,U,split=False):
    n,d = len(x),U.shape[-1]
    i,j = np.array(E).T
    H = np.zeros((n,d,n,d))
    H[i,:,j,:] = -U
    H[j,:,i,:] = -U.transpose(0,2,1)
    H = H.reshape(n*d,n*d)
    H.flat[::n*d+1] = np.repeat(np.bincount(np.r_[i,j])+.1*x[:,0],d)
    if split:
        H.flat[::n*d+1] += np.tile([0.]*4+[.03]*4,n)
    e = np.linalg.eigvalsh(H)
    return float(max(e[1::2]-e[::2]))


def run(d,n,seed):
    x,E,U = sphere(d,n,seed)
    J = np.array([[0.,-1],[1,0]])
    def test(V,B=None):
        return dict(**measure(n,E,V,B),gap=pair_gap(x,E,V))
    r = dict(d=d,n=n,seed=seed,edges=len(E),vector=test(U,J if d==2 else None))
    if d==4:
        a,b = np.triu_indices(4,1)
        W = U[:,a[:,None],a]*U[:,b[:,None],b]-U[:,a[:,None],b]*U[:,b[:,None],a]
        V = np.kron(np.eye(2),U)
        r["area"] = test(W)
        r["odd"] = test(V,np.kron(J,np.eye(4)))
        r["split"] = dict(**measure(n,E,V,onsite=np.diag([0.]*4+[.03]*4)),
                          gap=pair_gap(x,E,V,True))
    return r


def main():
    flat_rows = [flat(n) for n in (48,96)]
    rows = [run(d,n,s) for d in (2,4) for n in (16,32,64) for s in range(8)]
    def ok(r,k):
        return r["nullities"]==[k]*3 and (not k or r["error"]<1e-9)
    scores = dict(A=all(ok(r["shared"],0) and ok(r["ranked"],6) and ok(r["split"],0)
                        and r["contact_ranks"]==[1] for r in flat_rows),
                  B=all(ok(r["vector"],int(r["d"]==2)) for r in rows),
                  C=all(ok(r["area"],0) and ok(r["odd"],1) for r in rows if r["d"]==4),
                  D=all(r["vector"]["gap"]<1e-9 if r["d"]==2 else
                        r["odd"]["gap"]<1e-9 and ok(r["split"],0) and
                        min(r[k]["gap"] for k in ("vector","area","split"))>1e-6 for r in rows))
    OUT.mkdir(exist_ok=True)
    (OUT/"results.json").write_text(json.dumps(dict(flat=flat_rows,spheres=rows,scores=scores),indent=1)+"\n")
    print(scores,flat_rows)
    for d,k in [(2,"vector"),(4,"vector"),(4,"area"),(4,"odd"),(4,"split")]:
        a = [r[k] for r in rows if r["d"]==d]
        print(d,k,min(q["gap"] for q in a),max(q["gap"] for q in a),
              min(q["singular_values"][-1] for q in a),max(q.get("error",0) for q in a))


if __name__=="__main__":
    main()
