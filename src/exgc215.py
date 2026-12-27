"""EX-GC215. Run from repository root with NumPy."""
import os
os.environ["OPENBLAS_NUM_THREADS"] = os.environ["MKL_NUM_THREADS"] = "1"
from pathlib import Path
import json
import numpy as np

OUT = Path(__file__).resolve().parents[1]/"results/EX-GC215"


def curl(r):
    edge = {tuple(p):i for i,p in enumerate(r["edges"])}
    D = np.zeros((r["F"],r["E"]))
    for row,(i,j,k) in enumerate(r["triangles"]):
        D[row,[edge[i,j],edge[j,k],edge[i,k]]] = [1,1,-1]
    return np.sqrt(r["V"])[:,None]*D/np.sqrt(r["W"])


def beats(w,P):
    # Modal displacement (cos(at), +/- sin(bt)); physical probes P times displacement.
    a,b = w
    om = (a+b)/2
    dt = b-a
    scale = np.linalg.det(P)*om
    times = np.pi*np.arange(3)/(2*dt)
    slow = np.outer([1.,-1.],np.cos(dt*times))
    full = slow + np.outer([1.,-1.],dt/(2*om)*np.cos(2*om*times))
    return dict(omega=w.tolist(),probe=P.tolist(),times=times.tolist(),
                quarter_cycles=float(om/(4*dt)),scale=float(scale),
                slow_normalized=slow.tolist(),full_normalized=full.tolist(),
                fast_fraction=float(dt/(2*om)))


def network(r):
    C = curl(r)
    U,s,Vt = np.linalg.svd(C,full_matrices=False)
    m = r["r"]
    assert sum(s>1e-10*s[0])==m
    w = s[:m][::-1]
    gaps = np.diff(w)/w[1:]
    k = int(np.argmin(gaps))
    p = U[:,:m][:,::-1][:,k:k+2]
    # Best two distinct triangle readouts by absolute normalized minor.
    z = np.outer(p[:,0],p[:,1])
    i,j = np.unravel_index(np.argmax(np.triu(abs(z-z.T),1)),z.shape)
    P = p[[i,j]]
    # Choose the coordinate signs so the measured plus orientation starts positive.
    signs = np.array([np.sign(P[0,0]) or 1.,1.])
    signs[1] = np.sign(np.linalg.det(P))*signs[0]
    P = P*signs
    A = P*w[k:k+2]
    assert np.linalg.det(A)>0
    b = beats(w[k:k+2],A)
    return dict(seed=r["seed"],n=r["n"],m=m,closest=k,probes=[int(i),int(j)],
                min_relative_gap=float(min(gaps)),minor=float(np.linalg.det(P)),
                transverse_min_ratio=float(w[0]/w[-1]),
                pairs=[int(sum(gaps<=tol)) for tol in (1e-9,1e-8,1e-7)],**b)


def ring():
    L=18
    x = 2*np.pi*np.arange(L)/L
    modes = np.stack([np.cos(x),np.sin(x)],axis=1)/3
    sites = [0,4]
    P = modes[sites]
    w = np.sqrt(3-2*np.cos(x[1]))
    R = np.roll(np.eye(L),1,axis=0)
    K = 3*np.eye(L)-R-R.T
    clean = []
    for sense in (1,-1):
        t = np.linspace(0,40*np.pi/w,321)
        q = modes@np.array([np.cos(w*t),sense*np.sin(w*t)])
        v = w*modes@np.array([-np.sin(w*t),sense*np.cos(w*t)])
        energy = ((q*(K@q)+v*v).sum(0))/2
        area = q[0]*v[4]-q[4]*v[0]
        clean.append(dict(area=float(area.mean()),area_error=float(abs(area/(sense*w*np.linalg.det(P))-1).max()),
                          energy=float(energy.mean()),energy_error=float(abs(energy/w**2-1).max())))
    K[0,0]+=.05
    e,V = np.linalg.eigh(K)
    D = V[sites,1:3]
    D[:,1] *= np.sign(np.linalg.det(D))
    return dict(rank=int(np.linalg.matrix_rank(P)),omega=float(w),clean=clean,
                defect=beats(np.sqrt(e[1:3]),D))


def main():
    rows = [network(r) for r in json.loads((OUT.parent/"EX-GC214/results.json").read_text())]
    ctrl = ring()
    target = np.array([[1,0,-1],[-1,0,1]])
    for n in (12,20,32,None):
        group = [r for r in rows if not n or r["n"]==n]
        print(n,np.percentile([r["quarter_cycles"] for r in group],[0,50,100]))
    scores = dict(single=len(rows)==24 and sum(r["m"] for r in rows)==2531
                  and all(max(r["pairs"])==0 for r in rows),
                  beat=all(abs(np.array(r["slow_normalized"])-target).max()<1e-8
                           for r in rows+[ctrl["defect"]]),
                  control=ctrl["rank"]==2 and min(np.diff(ctrl["defect"]["omega"]))>1e-5
                  and all(max(p["area_error"],p["energy_error"])<1e-9 for p in ctrl["clean"]))
    print(scores,ctrl)
    print("min gap",min(r["min_relative_gap"] for r in rows),
          "min minor",min(r["minor"] for r in rows))
    OUT.mkdir(exist_ok=True)
    (OUT/"results.json").write_text(json.dumps(dict(rows=rows,ring=ctrl,scores=scores),
        indent=1,default=lambda v:v.item())+"\n")


if __name__=="__main__":
    main()
