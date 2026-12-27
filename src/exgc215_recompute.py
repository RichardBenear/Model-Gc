"""GC215: projected stiffness and independent phase-space evolution."""
import os
os.environ["OPENBLAS_NUM_THREADS"] = os.environ["MKL_NUM_THREADS"] = "1"
from pathlib import Path
import json
import numpy as np
from scipy.linalg import expm, null_space

P = Path(__file__).resolve().parents[1]/"results/EX-GC215"


def rates(A,w,times):
    out = []
    for sense in (1,-1):
        values = []
        for t in times:
            y = A@np.array([np.cos(w[0]*t),sense*np.sin(w[1]*t)])
            v = A@np.array([-w[0]*np.sin(w[0]*t),sense*w[1]*np.cos(w[1]*t)])
            values.append(np.linalg.det(np.stack([y,v])))
        out.append(values)
    return np.array(out)


def rebuild(src,r):
    ix = {tuple(e):i for i,e in enumerate(src["edges"])}
    W = np.sqrt(src["W"])
    grad = np.zeros((src["E"],src["n"]))
    for (a,b),i in ix.items():
        grad[i,[a,b]] = [-W[i],W[i]]
    Q = null_space(grad.T,rcond=1e-11)
    m = Q.shape[1]
    assert m==r["m"]
    H = np.zeros((m,m))
    probes = {}
    for h,tri in enumerate(src["triangles"]):
        z = np.zeros(m)
        for i in range(3):
            a = ix[tuple(tri[:i]+tri[i+1:])]
            z += (-1)**i*Q[a]/W[a]
        z *= np.sqrt(src["V"][h])
        H += np.outer(z,z)
        if h in r["probes"]:
            probes[h]=z
    e,V = np.linalg.eigh(H)
    w = np.sqrt(e)
    k = np.argmin(np.diff(w)/w[1:])
    assert k==r["closest"]
    A = np.stack([probes[h] for h in r["probes"]])@V[:,k:k+2]
    A[:,1] *= np.sign(np.linalg.det(A))
    signal = rates(A,w[k:k+2],r["times"])/r["scale"]
    # Time average of each cross term vanishes for nonzero sum and difference.
    assert w[k+1]>w[k]>0
    return dict(seed=r["seed"],frequency_error=float(abs(w/np.sqrt(src["spectrum"])-1).max()),
                rate_error=float(abs(signal-r["full_normalized"]).max()),
                posthoc_low_cycles=float((w[1]+w[0])/(8*(w[1]-w[0]))))


def evolve(r,defect):
    n=18
    I=np.eye(n)
    H=3*I-np.roll(I,1,axis=1)-np.roll(I,-1,axis=1)
    H[0,0]+=.05*defect
    D=np.block([[I*0,I],[-H,0*I]])
    if defect:
        e,V = np.linalg.eigh(H)
        basis = V[:,1:3].copy()
        basis[:,1] *= np.sign(np.linalg.det(basis[[0,4]]))
        times = r["defect"]["times"]
        ref = np.array(r["defect"]["full_normalized"])*r["defect"]["scale"]
        w = np.sqrt(e[2])
    else:
        x = 2*np.pi*np.arange(n)/n
        basis = np.stack([np.cos(x),np.sin(x)],axis=1)/3
        times = [0.,1.17,9.,100.]
        ref = np.array([c["area"] for c in r["clean"]])[:,None]
        w = r["omega"]
    states = np.stack([np.r_[basis[:,0],s*w*basis[:,1]] for s in (1,-1)]).T
    signals = []
    for t in times:
        y = expm(t*D)@states
        signals.append(y[0]*y[n+4]-y[4]*y[n])
    return float(abs(np.array(signals).T-ref).max()/abs(ref).max())


if __name__=="__main__":
    data = json.loads((P/"results.json").read_text())
    old = json.loads((P.parent/"EX-GC214/results.json").read_text())
    rows = [rebuild(s,r) for s,r in zip(old,data["rows"],strict=True)]
    f = max(r["frequency_error"] for r in rows)
    v = max(r["rate_error"] for r in rows)
    ring = [evolve(data["ring"],i) for i in (0,1)]
    low = np.percentile([r["posthoc_low_cycles"] for r in rows],[0,50,100])
    print(f,v,ring,low)
    out = dict(rows=rows,max_frequency_error=f,max_rate_error=v,ring_errors=ring,
               pass_check=f<1e-7 and v<1e-6 and max(ring)<1e-9)
    (P/"recompute.json").write_text(json.dumps(out,indent=1)+"\n")
