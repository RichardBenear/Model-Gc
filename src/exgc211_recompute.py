"""Independent checks in a uniform gauge. Run after exgc211.py."""
import os
os.environ["OPENBLAS_NUM_THREADS"] = os.environ["MKL_NUM_THREADS"] = "1"
import json
from pathlib import Path
import numpy as np

root = Path(__file__).resolve().parents[1]/"results/EX-GC211"
data = json.loads((root/"results.json").read_text())


def free(r):
    L = r["L"]
    n = L//2
    H = np.zeros((L,L),complex)
    J = H.copy()
    for d,t in [(1,1),(3,r.get("t3",0))]:
        shift = np.roll(np.eye(L),d,axis=0)
        hop = -t*np.exp(1j*d*(np.pi+r.get("delta",0))/L)*shift
        H += hop+hop.conj().T
        J += 1j*d*(hop-hop.conj().T)/L
    H += np.diag(np.where(np.arange(L)%r.get("period",1)==0,r.get("u",0),0))
    e,U = np.linalg.eigh(H)
    gap = e[n]-e[n-1]
    core = U[:,:n-1]
    edge = U[:,n-1:n+int(gap<1e-9)]
    currents = np.trace(core.conj().T@J@core).real + np.linalg.eigvalsh(edge.conj().T@J@edge)
    assert len(currents)==len(r["currents"])
    return max(abs(gap-r["gap"]),max(abs(currents-r["currents"])))


def dense(r):
    # Explicit fermion signs in uniform gauge, basis in integer order.
    L,V = r["L"],r["V"]
    states = [s for s in range(2**L) if s.bit_count()==L//2]
    ids = {s:i for i,s in enumerate(states)}
    H = np.zeros((len(states),)*2,complex)
    J = H.copy()
    for col,s in enumerate(states):
        for j in range(L):
            if not s>>j & 1:
                continue
            H[col,col] += V*((s>>((j+1)%L))&1)
            for d in [-1,1]:
                k = (j+d)%L
                if s>>k & 1:
                    continue
                b = s ^ (1<<j)
                parity = (b%2**j).bit_count()+(b%2**k).bit_count()
                row = ids[b | 1<<k]
                H[row,col] = -(-1)**parity*np.exp(1j*d*np.pi/L)
                J[row,col] = 1j*d*H[row,col]/L
    e,U = np.linalg.eigh(H)
    B = U[:,:2]
    return max(max(abs(e[:4]-r["levels"])),max(abs(np.linalg.eigvalsh(B.conj().T@J@B)-r["currents"])))


a = [free(r) for r in data["rings"]+data["band"] if not r.get("V",0)]
b = [dense(r) for r in data["rings"] if r["V"] and r["L"]<=10]
checks = dict(free_cases=len(a),free_max_error=max(a),dense_interacting_cases=len(b),
              dense_max_error=max(b),largest_residual=max(r["residual"] for r in data["rings"]))
assert len(a)==13 and len(b)==4 and max(a+b)<1e-9
print(checks)
(root/"recompute.json").write_text(json.dumps(checks,indent=2)+"\n")
