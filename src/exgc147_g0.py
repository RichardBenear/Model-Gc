"""EX-GC147 Stage 0, gate G0 (paper item 4): does the 4D exact-geodesic random spinor construction depend on the choice
of local frame?  The symmetric vierbein sqrt(g) is replaced by Lambda(x) sqrt(g), Lambda(x) in SO(4) a deterministic
function of position: 'smooth' (slowly varying, angles <= 0.6) and 'rough' (independent large rotation at every
vertex, angles up to ~pi).  Pass: ln|det K| equal to 1e-9 relative at all four masses.  CVM, our construction."""
import os
for _k in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS"): os.environ[_k] = "1"
import sys, json, time
from pathlib import Path
ROOT = Path(__file__).resolve().parents[1]; sys.path.insert(0, str(ROOT / 'src'))
import numpy as np
from scipy.linalg import expm
import exgc137 as A, exgc137b as B, exgc139 as N, exgc147_ledger as LG
MS = (0.3, 0.6, 0.9, 1.2); d = 4


class Framed(B.Metric):
    def __init__(self, base, mode, seed):
        self.__dict__.update(base.__dict__); self.base, self.mode = base, mode; r = np.random.default_rng(seed)
        self.W = r.normal(size=(6, d)) * (0.4 if mode == 'smooth' else 37.0); self.ph = r.uniform(0, 2 * np.pi, 6)
        self.amp = 0.6 if mode == 'smooth' else 1.6
    def g(self, X): return self.base.g(X)
    def rot(self, X):
        a = self.amp * np.sin(np.atleast_2d(X) @ self.W.T + self.ph); G = np.zeros((len(a), d, d)); k = 0
        for i in range(d):
            for j in range(i + 1, d): G[:, i, j] = a[:, k]; G[:, j, i] = -a[:, k]; k += 1
        return np.array([expm(x) for x in G])
    def E(self, X): return np.einsum('nab,nbc->nac', self.rot(X), self.base.E(X))


def main():
    t0 = time.process_time(); out = {}
    for s in range(2):
        rng = np.random.default_rng(147000000 + s); L = 4; Y = rng.random((rng.poisson(L ** d), d)) * L
        for kind in ('tt1', 'conf1'):
            base = B.Metric(kind, eps=0.3, L=L, d=d, n=1); X = base.remap(Y); F0 = N.Curved(X, base, L)
            f0 = {m: A.logdet(F0.operator(m)) for m in MS}
            for mode in ('smooth', 'rough'):
                key = f's{s}_{kind}_{mode}'
                try:
                    C = N.Curved(X, Framed(base, mode, 147100000 + s), L); f = {m: A.logdet(C.operator(m)) for m in MS}
                    out[key] = dict(maxrel=max(abs(f[m] - f0[m]) / abs(f0[m]) for m in MS), diff={str(m): f[m] - f0[m] for m in MS},
                                    edges_same=bool(len(C.l) == len(F0.l) and C.keys == F0.keys))
                except Exception as ex: out[key] = dict(error=repr(ex))
                print(key, out[key], flush=True)
    cpu = time.process_time() - t0; LG.add('G0', cpu)
    (ROOT / 'results/EX-GC147/stage0/G0.json').write_text(json.dumps(dict(out=out, cpu_s=cpu), indent=1) + '\n')


if __name__ == '__main__': main()
