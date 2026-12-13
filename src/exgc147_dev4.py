"""EX-GC147 development: placement-noise control by phase pairing.  For a contact-like local noise the response to
h cos(kx) plus the response to h sin(kx) equals the response to the uniform strain h (cos^2 + sin^2 = 1), whose
expectation is a tiny known finite-box number.  Exact LU finite differences at box 4.  CVM, our construction.
Usage: python src/exgc147_dev4.py L n seed"""
import os
for _k in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS"): os.environ[_k] = "1"
import sys, json, time
from pathlib import Path
ROOT = Path(__file__).resolve().parents[1]; sys.path.insert(0, str(ROOT / 'src'))
import numpy as np
import exgc137 as A, exgc137b as B, exgc139 as N
PV = [(0.3, 1.0), (0.6, -2.0), (0.9, 9 / 7), (1.2, -2 / 7)]; d = 4; DL = 0.01


class Shifted(B.Metric):
    """tt1 with sin instead of cos: the cos metric evaluated at x2 + L/(4n)... i.e. cos(k(x2 - q)) with q = L/(4n)."""
    def __init__(self, eps, n, L):
        super().__init__('tt1', eps=eps, n=n, L=L, d=d); self.q = L / (4 * n)
    def g(self, X):
        X = np.atleast_2d(X).copy(); X[:, 2] -= self.q; return super().g(X)


def uniform(eps):
    a = np.sqrt(1 + eps * eps); M = np.eye(4); M[0, 0] = M[1, 1] = a; M[0, 1] = M[1, 0] = eps; return B.Metric('const', L=4.0, d=d, M=M)


def d2(Y, L, mk):
    F = {}; t0 = time.process_time()
    for e in (0.0, DL, -DL):
        met = mk(e); C = N.Curved(Y, met, L); F[e] = {m: A.logdet(C.operator(m)) for m, _ in PV}
    return sum(c * (F[DL][m] + F[-DL][m] - 2 * F[0.0][m]) / DL ** 2 for m, c in PV), time.process_time() - t0


def main(L, n, seed):
    rng = np.random.default_rng(seed); Y = rng.random((rng.poisson(L ** d), d)) * L; out = dict(L=L, n=n, seed=seed, N=len(Y))
    out['cos'], tc = d2(Y, L, lambda e: B.Metric('tt1', eps=e, n=n, L=L, d=d))
    print('cos', out['cos'], flush=True); out['sin'], ts = d2(Y, L, lambda e: Shifted(e, n, L)); print('sin', out['sin'], flush=True)
    out['uni'], tu = d2(Y, L, uniform)
    out['comb'] = out['cos'] + out['sin'] - out['uni']; out['cpu_s'] = tc + ts + tu
    print(json.dumps(out)); (ROOT / 'results/EX-GC147/dev' / f'dev4_L{L}_n{n}_s{seed}.json').write_text(json.dumps(out, indent=1) + '\n')


if __name__ == '__main__':
    a = sys.argv[1:]; main(int(a[0]), int(a[1]), int(a[2]))
