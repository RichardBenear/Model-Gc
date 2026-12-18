"""EX-GC154 desk calculation: continuum forecast of the box-8 TT ripple response D = 2 [Pi(n=2) - Pi(n=1)] (cos and
sin phases are equal in the continuum) for the same metric channel (tt1), antiperiodic 4-torus, per regulator mass,
using the exgc137c spectral code (plane waves in x0, x1, x3 with |p_i| <= Lam; pseudo-spectral grid of Nz points in
x2).  Pi = d^2/deps^2 ln|det(D + m)| by central differences (eps = +-0.01).  Regulator sums converge as Lam, Nz grow
(checked).  CVM, our construction.
    python src/exgc154_cont.py <Lam> <zfac> [masses comma list]      -> results/EX-GC154/cont_Lam{Lam}_z{zfac}.json"""
import os
for _k in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS"): os.environ[_k] = "1"
import sys, json, time
from pathlib import Path
from multiprocessing import Pool
ROOT = Path(__file__).resolve().parents[1]; sys.path.insert(0, str(ROOT / 'src'))
import numpy as np
import exgc137b as B, exgc137c as Cc
L = 8.0; d = 4; DL = float(os.environ.get("GC154_DL", 0.01))
MASSES = [0.075, 0.15, 0.225, 0.3, 0.45, 0.6, 0.9, 1.2, 1.8, 2.4]
OUT = ROOT / 'results/EX-GC154'


def task(a):
    m, n, e, Lam, Nz = a
    met = B.Metric('flat', L=L, d=d) if n == 0 else B.Metric('tt1', eps=e, n=n, L=L, d=d)
    return a, Cc.logdet_curved(met, L, m, Lam, Nz)


def run(Lam, zf, masses, W=4):
    Nz = int(zf * L); t0 = time.time()
    jobs = [(m, 0, 0.0, Lam, Nz) for m in masses] + [(m, n, e, Lam, Nz) for m in masses for n in (1, 2) for e in (DL, -DL)]
    with Pool(W) as p: R = dict(p.map(task, jobs))
    out = dict(L=L, Lam=Lam, Nz=Nz, DL=DL, per_mass={})
    for m in masses:
        F0 = R[(m, 0, 0.0, Lam, Nz)]
        Pi = {n: (R[(m, n, DL, Lam, Nz)] + R[(m, n, -DL, Lam, Nz)] - 2 * F0) / DL ** 2 for n in (1, 2)}
        out['per_mass'][str(m)] = dict(Pi1=Pi[1], Pi2=Pi[2], D=2 * (Pi[2] - Pi[1]))
    out['wall_s'] = time.time() - t0; OUT.mkdir(parents=True, exist_ok=True)
    (OUT / f'cont_Lam{Lam}_z{zf}_d{DL}.json').write_text(json.dumps(out, indent=1) + '\n'); return out


if __name__ == '__main__':
    a = sys.argv[1:]; ms = [float(x) for x in a[2].split(',')] if len(a) > 2 else MASSES
    o = run(float(a[0]), float(a[1]), ms); print(json.dumps(o, indent=1))
