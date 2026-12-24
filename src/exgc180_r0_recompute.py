"""EX-GC180 R0 separate recompute.
(1) Lattice: the per-flavour inertia at L = 24 via the loop-per-k code of src/exgc102_recompute.kt0 (independent of the
vectorised route in src/exgc180_r0.py), compared with exgc180_r0.inertia.
(2) Continuum: 4x4 Dirac H(p) = alpha.p + beta m, scale derivative -alpha.p, pair matrix elements and denominators
computed numerically on a radial grid, PV-weighted (design A), compared with the closed form -STr m^2 ln m^2/(8 pi^2).
python src/exgc180_r0_recompute.py -> results/EX-GC180/EX-GC180_R0_recompute.json"""
import json, sys, importlib.util
from pathlib import Path
import numpy as np
from scipy.integrate import quad
spec = importlib.util.spec_from_file_location('r0', 'src/exgc180_r0.py')
src = Path('src/exgc180_r0.py').read_text().split('t0 = time.process_time()')[0]; ns = {}; exec(src, ns)
k102 = Path('src/exgc102_recompute.py').read_text().split('res = json.loads')[0]; ns2 = {'__file__': 'src/exgc102_recompute.py'}; exec(k102, ns2)
out = {}
Hh = ns['hop'](24)
for m in (0.2, 0.5):
    a, b = ns['inertia'](Hh, m), ns2['kt0'](24, m); out[f'lattice_L24_m{m}'] = dict(vectorised=a, loop=b, rel=a / b - 1)
sx = np.array([[0, 1], [1, 0]]); sz = np.diag([1., -1]); Z = np.zeros((2, 2))
alpha_z = np.block([[Z, sz], [sz, Z]]); beta = np.block([[np.eye(2), Z], [Z, -np.eye(2)]])
def Mcont(m):   # per Dirac field per unit volume; p along z by isotropy, density 4 pi p^2/(2 pi)^3
    def f(p):
        e, V = np.linalg.eigh(p * alpha_z + m * beta); A = V.T @ (-p * alpha_z) @ V; h = e < 0
        return 2 * (np.abs(A[np.ix_(h, ~h)]) ** 2 / (e[~h][None, :] - e[h][:, None]) ** 3).sum() * 4 * np.pi * p * p / (2 * np.pi) ** 3
    return f
BASE = np.arange(1, 7.0); A = np.array([[x ** e for x in BASE[3:]] for e in (0, 2, 4)]); b = -np.array([sum(x ** e for x in BASE[:3]) for e in (0, 2, 4)])
C = np.r_[np.ones(3), np.linalg.solve(A, b)]
for mu in (0.1, 0.05):
    ms = mu * BASE; Lam = 2000.0
    tot = sum(c * quad(Mcont(m), 0, Lam, limit=400, points=[m, 10 * m])[0] for c, m in zip(C, ms))
    closed = -np.sum(C * ms ** 2 * np.log(ms ** 2)) / (8 * np.pi ** 2)
    out[f'continuum_mu{mu}'] = dict(numeric=tot, closed_form=closed, rel=tot / closed - 1)
Path('results/EX-GC180/EX-GC180_R0_recompute.json').write_text(json.dumps(out, indent=1) + '\n'); print(json.dumps(out, indent=1))
