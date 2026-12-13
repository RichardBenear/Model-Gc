"""EX-GC147 Stage 0, G3: continuum targets (exgc137c spectral code, finite antiperiodic box) for the PV-summed second
derivative of ln det along each channel; cos phase and uniform strain (the sin phase equals cos in the continuum by
translation symmetry).  Two cutoffs (Lam, Nz/L) for convergence.  CVM, our construction.
Usage: python src/exgc147_g3.py tt L n1,n2,..   |  python src/exgc147_g3.py other L"""
import os
for _k in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS"): os.environ[_k] = "1"
import sys, json, time
from pathlib import Path
ROOT = Path(__file__).resolve().parents[1]; sys.path.insert(0, str(ROOT / 'src'))
import numpy as np
import exgc137b as B, exgc137c as Cc, exgc147_dev4 as D4, exgc147_ledger as LG
PV = [(0.3, 1.0), (0.6, -2.0), (0.9, 9 / 7), (1.2, -2 / 7)]; d = 4; DL = 0.01


class Met(B.Metric):
    """extra channels: 'lapse' g00 = 1 + eps c;  'newton' g00 = 1 + 2 eps c, g_ii = 1 - 2 eps c;  uniform versions
    ('ulapse', 'unewton', 'uconf') use c = 1."""
    def g(self, X):
        X = np.atleast_2d(X); n = len(X); I = np.broadcast_to(np.eye(d), (n, d, d)).copy(); e = self.eps
        c = np.ones(n) if self.kind.startswith('u') else np.cos(self.k * X[:, 2]); k = self.kind.lstrip('u')
        if k == 'lapse': I[:, 0, 0] = 1 + e * c; return I
        if k == 'newton':
            I[:, 0, 0] = 1 + 2 * e * c
            for i in (1, 2, 3): I[:, i, i] = 1 - 2 * e * c
            return I
        if k == 'conf': return I * np.exp(2 * e * c)[:, None, None]
        return super().g(X)


def d2(mk, L, Lam, Nz):
    tot = 0.0
    for m, c in PV:
        F = {e: Cc.logdet_curved(mk(e), L, m, Lam, Nz) for e in (0.0, DL, -DL)}; tot += c * (F[DL] + F[-DL] - 2 * F[0.0]) / DL ** 2
    return tot


def main(which, L, ns):
    t0 = time.process_time(); out = dict(which=which, L=L, cut={})
    for Lam, z in ((4, 4), (6, 6)):
        Nz = int(z * L); key = f'{Lam},{Nz}'; r = {}
        if which == 'tt':
            r['uni'] = d2(lambda e: D4.uniform(e), float(L), Lam, Nz)
            for n in ns: r[f'cos_n{n}'] = d2(lambda e, n=n: B.Metric('tt1', eps=e, n=n, L=float(L), d=d), float(L), Lam, Nz)
        else:
            for kind in ('conf', 'uconf', 'lapse', 'ulapse', 'newton', 'unewton'):
                r[kind] = d2(lambda e, kind=kind: Met(kind, eps=e, n=1, L=float(L), d=d), float(L), Lam, Nz)
        out['cut'][key] = r; print(key, r, flush=True)
    out['cpu_s'] = time.process_time() - t0; LG.add('G3', out['cpu_s'], which=which, L=L)
    (ROOT / 'results/EX-GC147/stage0' / f'G3_{which}_L{L}.json').write_text(json.dumps(out, indent=1) + '\n')


if __name__ == '__main__':
    a = sys.argv[1:]; main(a[0], int(a[1]), [int(x) for x in a[2].split(',')] if len(a) > 2 else [1])
