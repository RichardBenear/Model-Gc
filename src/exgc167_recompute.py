"""EX-GC167 recomputation path (separate code for the scored numbers; shares the GC166 tables, the radial Dirac
shooting solver and the kernel / slab records). Recomputes from the committed node values: E(rho_eff) for the main
optimum (different spline routine, Simpson on 4800 points, shooting level), B at rho = 1, the geometry factors
(Gauss-Legendre radial transform), and rho_eff. -> results/EX-GC167/exgc167_recompute.json. Our construction."""
import os
for k in ('OPENBLAS_NUM_THREADS', 'MKL_NUM_THREADS', 'OMP_NUM_THREADS'):
    os.environ[k] = '1'
import json, sys
from pathlib import Path
import numpy as np
from scipy.interpolate import make_interp_spline
from scipy.integrate import simpson
sys.path.insert(0, str(Path(__file__).resolve().parent))
import exgc165_bag as B5
import exgc166_bag as C

ROOT = Path(__file__).resolve().parents[1]
D = ROOT / 'results/EX-GC167'
RK = np.arange(0.0, 90.1, 5.0)
n, T = 16, 0.5
minf = 2 * T * np.sin(np.pi / (2 * n))
Zs, Vs = C.tables(n)


def prof(vals, r):
    s = make_interp_spline(RK, vals, k=3, bc_type=([(1, 0.0)], [(1, 0.0)]))
    th = np.where(r <= 90, s(np.minimum(r, 90)), np.pi)
    return np.clip(th, np.pi / 64, np.pi), np.where(r <= 90, s(np.minimum(r, 90), 1), 0.0)


def energy(vals, N, rho):
    r = np.linspace(1e-6, 90, 4801)
    th, dth = prof(vals, r)
    f = 4 * np.pi * r ** 2 * n * (Vs(th) + rho * 0.5 * Zs(th) * dth ** 2)
    rr = np.linspace(0.1, 90 * 1.3 + 25 / minf, 2400)
    m = 2 * T * np.sin(prof(vals, rr)[0] / (2 * n))
    e0 = B5.dirac_e0(rr, m, minf)
    return (N * e0 + simpson(f, x=r)) / (N * minf)


def geometry(vals, run, Z):
    x, w = np.polynomial.legendre.leggauss(400)
    r, wr = 45 * (x + 1), 45 * w
    dl = prof(vals, r)[0] - np.pi
    q, wq, dP = np.array(run['q']), np.array(run['wq']), np.array(run['Pi']) - run['Pi0']
    F3 = np.array([4 * np.pi * np.sum(wr * r ** 2 * dl * np.sin(qq * r) / (qq * r)) for qq in q])
    F1 = np.array([2 * np.sum(wr * dl * np.cos(qq * r)) for qq in q])
    rs = np.sum(wq * q ** 2 * dP * F3 ** 2) / np.sum(wq * Z * q ** 4 * F3 ** 2)
    rp = np.sum(wq * dP * F1 ** 2) / np.sum(wq * Z * q ** 2 * F1 ** 2)
    return rs / rp


s1 = json.loads((D / 'exgc167_s1_n16.json').read_text())
s2 = json.loads((D / 'exgc167_s2_n16.json').read_text())
s3 = json.loads((D / 'exgc167_s3_n16.json').read_text())
K = json.loads((D / 'exgc167_kernel.json').read_text())
v1 = np.array(next(r['vals'] for r in s1['rows'] if r['rho'] == 1.0 and r['N'] == 8))
g = [geometry(v1, run, float(Zs(run['theta0']))) for run in K['runs'] if run['k'] == 31]
rho_eff = s2['Lx240']['rho_pl'] * np.mean(g)
out = dict(g=g, rho_eff=rho_eff, rho_eff_main=s3['rho_eff'],
           B_main=1 - energy(np.array(s3['main']['vals']), 8, rho_eff), B_main_engine=s3['main']['B'],
           B_rho1=1 - energy(v1, 8, 1.0), B_rho1_engine=s3['B_of_rho']['1.0'])
print(out)
(D / 'exgc167_recompute.json').write_text(json.dumps(out, indent=1))
