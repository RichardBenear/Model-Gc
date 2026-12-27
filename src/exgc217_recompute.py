"""GC217 scoring and independent local clipping + adaptive checks."""
import os
os.environ["OPENBLAS_NUM_THREADS"]=os.environ["MKL_NUM_THREADS"]="1"
from pathlib import Path
import json
import numpy as np
from scipy.spatial import HalfspaceIntersection, distance
from scipy.sparse import csr_matrix
from scipy.integrate import solve_ivp
from scipy.sparse.csgraph import laplacian
from scipy.sparse.linalg import eigsh

P=Path(__file__).resolve().parents[1]/"results/EX-GC217"
sizes=[32,128,512,2048]
rows={n:[json.loads((P/f"n{n}_s{s}.json").read_text()) for s in range(4)] for n in sizes}


def verify(r):
    g=r["graph"]
    n,s=g["n"],g["s"]
    rng=np.random.default_rng(217000+10*n+s)
    x=rng.random((n,4))
    v=rng.uniform(-.5,.5,n)
    v-=v.mean()
    p=rng.uniform(-.05,.05,n)*g["phase_factor"]
    # Local coordinates; omit only planes farther than twice the cell radius.
    arcs=[]
    for i,a in enumerate(x):
        d=x-a
        d2=(d*d).sum(1)
        order=np.argsort(d2)[1:]
        walls=np.column_stack([np.r_[np.eye(4),-np.eye(4)],np.r_[a-1,-a]])
        k=min(96,n-1)
        while True:
            ids=order[:k]
            h=HalfspaceIntersection(np.vstack([walls,np.column_stack([d[ids],-.5*d2[ids]])]),np.zeros(4))
            if k==n-1 or d2[order[k]]>4*(h.intersections**2).sum(1).max():
                break
            k=min(2*k,n-1)
        active=set(j-8 for face in h.dual_facets for j in face if j>=8)
        arcs.extend((i,ids[j]) for j in active)
    i,j=np.array(arcs).T
    A=csr_matrix((np.ones(len(arcs)),(i,j)),shape=(n,n))
    assert (A-A.T).nnz==0 and len(i)==2*g["edges"]
    L=laplacian(A).tocsr()*(n/len(i))
    gap=max(eigsh(L,k=2,which="SM",return_eigenvectors=False,v0=np.cos(np.arange(n)),tol=1e-10))
    z=np.exp(1j*p)
    assert abs(gap-g["gap"])<1e-9 and abs(np.vdot(z,L@z).real/n-.00082)<1e-12
    if s:
        return dict(n=n,s=s,gap_error=float(abs(gap-g["gap"])))
    def rhs(t,w):
        return -1j*(L@w+(v+8*(w.real**2+w.imag**2-1))*w)
    sol=solve_ivp(rhs,(0,2),z,method="DOP853",rtol=2e-12,atol=1e-13)
    assert sol.success
    a=np.array(r["main"]["early"])
    diff=float(max(abs(sol.y[:,-1]-a[:,0]-1j*a[:,1])))
    D=distance.pdist(x)*n**.25
    assert sum((D>=.75)&(D<=1.25))==g["local_pairs"] and sum(D>=n**.25)==g["far_pairs"]
    return dict(n=n,s=s,gap_error=float(abs(gap-g["gap"])),adaptive=diff)


def late(r,k,arm="main"):
    return r[arm]["late"][k]["mean"]


def median(v):
    return float(np.median(v))


def summarize(group):
    keys="R phase edge local far weak_fraction".split()
    return dict(global_pass=sum(min(late(r,"R"),late(r,"phase"))>=.95 for r in group),
        local_pass=sum(min(late(r,"edge"),late(r,"local"))>=.98 for r in group),
        no_slip=sum(r["graph"]["no_slip"] for r in group),
        graph={k:median([r["graph"][k] for r in group]) for k in ("gap","degree","budget","bound","edge_bound")},
        min_bound=min(r["graph"]["bound"] for r in group),
        min_edge_bound=min(r["graph"]["edge_bound"] for r in group),
        gain=median([late(r,"R")-late(r,"R","linear") for r in group]),
        contrast=median([late(r,"local")-late(r,"far") for r in group]),
        medians={a:{k:median([late(r,k,a) for r in group]) for k in keys} for a in ("main","linear")},
        ranges={k:[min(late(r,k) for r in group),max(late(r,k) for r in group)] for k in keys},
        min_sampled={k:min(r["main"]["all"][k]["minimum"] for r in group) for k in keys+["worst_edge"]})


if __name__=="__main__":
    checks=[verify(r) for n in sizes for r in (rows[n] if n==32 else rows[n][:1])]
    summary={n:summarize(rows[n]) for n in sizes}
    last=summary[2048]
    allrows=sum(rows.values(),[])
    errs={k:max(r[a]["all"][k]["maximum"] for r in allrows
                for a in ("main","linear","half") if a in r) for k in ("energy","norm")}
    errs["adaptive"]=max(c.get("adaptive",0.) for c in checks)
    errs["half"]=max(abs(late(r,k)-late(r,k,"half")) for r in allrows if "half" in r for k in ("R","local"))
    errs["extension"]=max(abs(late(r,k)-r["main"]["extension"][k]["mean"])
                         for r in allrows if "half" in r for k in ("R","local"))
    scores=dict(A=all(a["global_pass"]>=3 for a in summary.values()) and last["gain"]>.03,
        B=all(a["local_pass"]>=3 for a in summary.values()) and last["contrast"]<.05,
        C=summary[32]["graph"]["gap"]>last["graph"]["gap"] and last["no_slip"]==0 and
          all(a["min_edge_bound"]>.90 for a in summary.values()),
        D=all(errs[k]<v for k,v in dict(energy=1e-4,norm=1e-6,adaptive=.003,half=.002,extension=.01).items()))
    print(scores,errs,checks)
    for n,a in summary.items():
        print(n,a["medians"],a["no_slip"],a["graph"],a["min_bound"],a["min_edge_bound"],a["gain"])
    (P/"scores.json").write_text(json.dumps(dict(summary=summary,scores=scores,errors=errs,checks=checks),indent=1)+"\n")
