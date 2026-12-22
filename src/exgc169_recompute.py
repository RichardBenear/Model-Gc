"""EX-GC169 recomputation path for the weights W (n = 12, 14): different spline routine, Simpson integration and the
shooting level solver, from the committed lapse tables and GC168 node values (shares the tables and solver module).
-> results/EX-GC169/exgc169_recompute.json. Our construction."""
import json, sys
from pathlib import Path
import numpy as np
from scipy.interpolate import make_interp_spline, CubicSpline
from scipy.integrate import simpson
sys.path.insert(0, str(Path(__file__).resolve().parent))
import exgc165_bag as B5
import exgc169 as G

RK, T = np.arange(0.0, 90.1, 5.0), 0.5


def prof(vals, r):
    s = make_interp_spline(RK, vals, k=3, bc_type=([(1, 0.0)], [(1, 0.0)]))
    return (np.clip(np.where(r <= 90, s(np.minimum(r, 90)), np.pi), np.pi / 64, np.pi),
            np.where(r <= 90, s(np.minimum(r, 90), 1), 0.0))


def energy(n, N, vals, rho):
    A = json.loads(G.tab_file(n, N).read_text())
    o = np.argsort(A['theta'])
    Zs = CubicSpline(np.array(A['theta'])[o], np.array(A['Z'])[o]); Vs = CubicSpline(A['thetaV'], A['V'])
    minf = 2 * T * np.sin(np.pi / (2 * n))
    r = np.linspace(1e-6, 90, 4801)
    th, dth = prof(vals, r)
    field = simpson(4 * np.pi * r ** 2 * n * (Vs(th) + rho * 0.5 * Zs(th) * dth ** 2), x=r)
    rr = np.linspace(0.1, 90 * 1.3 + 25 / minf, 2400)
    m = 2 * T * np.sin(prof(vals, rr)[0] / (2 * n))
    return 8 * N * N * B5.dirac_e0(rr, m / N, minf / N) + field


out = {}
W = json.loads((G.D / 'exgc169_weight.json').read_text())
for n in (12, 14):
    S = json.loads((G.ROOT / f'results/EX-GC168/exgc168_slab_n{n}.json').read_text())
    v, rho = np.array(S['vals']), S['rho']
    E1 = W['rings'][str(n)]['E1']
    out[str(n)] = dict(W=(energy(n, 1.01, v, rho) - energy(n, 0.99, v, rho)) / (0.02 * E1), W_engine=W['rings'][str(n)]['W']['0.01']['W'])
    print(n, out[str(n)])
(G.D / 'exgc169_recompute.json').write_text(json.dumps(out, indent=1))
