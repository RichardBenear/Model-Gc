"""EX-GC216. Run from repository root with NumPy."""
import os
os.environ["OPENBLAS_NUM_THREADS"] = os.environ["MKL_NUM_THREADS"] = "1"
import json
from pathlib import Path
import numpy as np

OUT = Path(__file__).resolve().parents[1]/"results/EX-GC216"
G = np.array([0.,2.,8.,32.]*2)
START = ["jitter","random"]


def run(row,dt):
    n = row["n"]
    i,j = np.array(row["edges"]).T
    L = np.zeros((n,n))
    L[i,j] = L[j,i] = -1
    L += np.diag(-L.sum(1))
    L /= 2*len(i)/n
    w,U = np.linalg.eigh(L)
    assert w[1]>0
    rng = np.random.default_rng(216000+row["seed"])
    e = rng.uniform(-.5,.5,n)
    e -= e.mean()
    phi = np.stack([rng.uniform(-a,a,n) for a in (.05,np.pi)],axis=1)
    z0 = np.exp(1j*phi.repeat(4,axis=1))
    def energy(z):
        rho = abs(z)**2-1
        return ((z.conj()*(L@z)).real+e[:,None]*rho+.5*G*rho**2).sum(0)
    half = (U*np.exp(-.5j*w*dt))@U.T
    def step(z,d,A):
        v = A@z
        v *= np.exp(-1j*d*(e[:,None]+G*(abs(v)**2-1)))
        return A@v
    z = z0.copy()
    E0 = energy(z)
    sample = round(.2/dt)
    norm,drift = 0.,np.zeros(8)
    records = []
    free = []
    for h in range(round(200/dt)+1):
        if h:
            z = step(z,dt,half)
        if h%sample:
            continue
        if h==round(2/dt):
            early = z.copy()
            back = z.copy()
            for _ in range(h):
                back = step(back,-dt,half.conj())
            reverse = float(abs(back[:,:4]-z0[:,:4]).max())
        norm = max(norm,float(abs((abs(z)**2).mean(0)-1).max()))
        drift = np.maximum(drift,abs(energy(z)-E0)/n)
        R = abs(z.mean(0))
        phase = abs((z/abs(z)).mean(0))
        records.append([R,phase])
        free.append(abs(np.exp(1j*(phi-h*dt*e[:,None])).mean(0)))
    records = np.array(records)
    free = np.array(free)
    arms = []
    for k,g in enumerate(G):
        gap = None if g==0 else float((E0[k]+e@e/(2*g))/w[1])
        R,phase = records[:,:,k].T
        arms.append(dict(start=START[k//4],g=int(g),initial_energy=float(E0[k]),energy_error=float(drift[k]),
                         bound=None if gap is None else float(np.sqrt(max(0,1-gap/n))),
                         no_slip=None if gap is None else gap<1,
                         min_R=float(R.min()),min_phase=float(phase.min()),
                         late_R=float(R[500:].mean()),late_phase=float(phase[500:].mean()),
                         late_R_sd=float(R[500:].std())))
    return dict(seed=row["seed"],n=n,dt=dt,lambda2=float(w[1]),arms=arms,
                early=np.stack((early[:,:4].real,early[:,:4].imag),axis=-1).tolist(),
                uncoupled_late=free[500:].mean(0).tolist(),reverse=reverse,norm=norm,energy=float(drift.max()))


if __name__=="__main__":
    graphs=json.loads((OUT.parent/"EX-GC214/results.json").read_text())
    rows=[run(r,.01) for r in graphs]
    half=[run(r,.005) for r in graphs[::8]]
    OUT.mkdir(exist_ok=True)
    (OUT/"runs.json").write_text(json.dumps(dict(rows=rows,half=half),indent=1)+"\n")
    print("max errors",*[max(r[k] for r in rows+half) for k in ("norm","energy","reverse")])
    for k in range(8):
        print(k,np.median([r["arms"][k]["late_R"] for r in rows]))
