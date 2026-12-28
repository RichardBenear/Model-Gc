"""EX-GC211. Run python src/exgc211.py (numpy, scipy)."""
import os
os.environ["OPENBLAS_NUM_THREADS"] = os.environ["MKL_NUM_THREADS"] = "1"
import itertools, json
from pathlib import Path
import numpy as np
from scipy.sparse import csr_matrix, diags
from scipy.sparse.linalg import eigsh

OUT = Path(__file__).resolve().parents[1] / "results/EX-GC211"


def operators(L):
    """Odd N: cyclic fermion permutation has sign +1. Flux seam has sign -1."""
    states = [sum(1 << j for j in occ) for occ in itertools.combinations(range(L), L//2)]
    index = {s: i for i, s in enumerate(states)}
    d = len(states)
    wrap = lambda s: ((s << 1) % (1 << L)) | (s >> (L-1))
    T = csr_matrix(([(-1)**(s >> (L-1)) for s in states],
                    ([index[wrap(s)] for s in states], range(d))), shape=(d,d))
    row, col, val = [], [], []
    for i, s in enumerate(states):
        for j in range(L):
            a, b = 1 << j, 1 << ((j+1) % L)
            if s & a and not s & b:
                row.append(index[s ^ a ^ b])
                col.append(i)
                val.append(1 if b == 1 else -1)
    F = csr_matrix((val, (row,col)), shape=(d,d), dtype=float)
    nn = np.array([(s & wrap(s)).bit_count() for s in states])
    return np.array(states), T, F, nn


def solve(L, ops, V, u=0., step=1):
    states,T,F,nn = ops
    mask = sum(1 << j for j in range(0,L,step))
    H = F + F.T + diags(V*nn + u*np.array([int(s & mask).bit_count() for s in states]))
    # J = dH/dPhi with incremental phase distributed over all links.
    J = (F-F.T)/L  # multiply by i after projection
    d = len(states)
    if d < 100:
        e,U = np.linalg.eigh(H.toarray())
        e,U = e[:4],U[:,:4]
    else:
        e,U = eigsh(H,k=4,which="SA",tol=1e-13,ncv=44,
                    v0=np.random.default_rng(211).normal(size=d))
    residual = np.linalg.norm(H@U-U*e,axis=0).max()
    pair = e[1]-e[0] < 1e-9
    B = U[:,:2 if pair else 1]
    currents = np.linalg.eigvalsh(1j*(B.T@(J@B)))
    R = T**step
    assert (R@H-H@R).nnz == 0
    assert np.linalg.norm(B.T@B-np.eye(B.shape[1])) < 1e-8
    assert residual < 1e-8
    return dict(L=L,V=V,u=u,period=step,levels=e.tolist(),gap=float(e[1]-e[0]),
                next_gap=float(e[2]-e[1]),currents=currents.tolist(),
                translation_phases=np.angle(np.linalg.eigvals(B.T@(R@B))).tolist(),
                residual=float(residual))


def band(L,delta=0.,t3=0.):
    q = (np.pi+delta-2*np.pi*np.arange(L))/L
    E = -2*(np.cos(q)+t3*np.cos(3*q))
    I = 2*(np.sin(q)+3*t3*np.sin(3*q))/L
    k = np.argsort(E)
    n = L//2
    gap = float(E[k[n]]-E[k[n-1]])
    currents = [float(I[k[:n-1]].sum()+I[j]) for j in k[n-1:n+(gap<1e-9)]]
    return dict(L=L,delta=delta,t3=t3,gap=gap,currents=sorted(currents))


def main():
    rows = []
    for L in (6,10,14,18):
        ops = operators(L)
        T = ops[1]
        assert np.all((T**L).diagonal()==-1)
        for V in (0,1,4):
            rows.append(solve(L,ops,V))
        if L==18:
            for V in (0,1):
                for step in (18,3,2):
                    rows.append(solve(L,ops,V,.05,step))
            rows.extend(solve(L,ops,0,u,18) for u in (.001,.01))
    even = band(16)
    det = [band(18,d) for d in (-.01,.01)]
    cubic = band(18,t3=1/3)
    def paired(r):
        a=r["currents"]
        return len(a)==2 and abs(sum(a))<1e-9 and a[1]>1e-6 and r["next_gap"]>1e-6
    def split(r):
        return r["gap"]>1e-5 and abs(r["currents"][0])<1e-9
    scores = dict(
        S1=all(paired(r) and (r["V"]!=0 or abs(r["currents"][1]-2/r["L"])<1e-9)
               for r in rows if not r["u"]),
        S2=all(split(r) and (r["V"]!=0 or abs(r["gap"]*9/r["u"]-1)<.02)
               for r in rows if r["period"]==18),
        S3=even["gap"]>1e-5 and all(paired(r) if r["period"]==3 else split(r)
                                    for r in rows if r["period"] in (2,3)),
        S4=all(abs(r["gap"]*18/.04-1)<.01 for r in det)
           and det[0]["currents"][0]*det[1]["currents"][0]<0,
        S5=len(cubic["currents"])==2 and max(map(abs,cubic["currents"]))<1e-9)
    OUT.mkdir(exist_ok=True,parents=True)
    (OUT/"results.json").write_text(json.dumps(dict(rings=rows,band=[even,*det,cubic],
        scores=scores),indent=2,default=float)+"\n")
    print(scores)
    for r in rows:
        print(r["L"],r["V"],r["period"],r["u"],r["gap"],r["currents"][-1])
    print(even,det,cubic)


if __name__=="__main__":
    main()
