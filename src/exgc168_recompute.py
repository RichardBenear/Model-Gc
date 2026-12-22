"""EX-GC168 recomputation path: B at the exact-slab optimum of each bound ring (12, 14) from the committed node values,
with a different spline routine, Simpson integration and the shooting level solver (shares the tables and solver
module with the engine). -> results/EX-GC168/exgc168_recompute.json. Our construction."""
import json, sys
from pathlib import Path
import numpy as np
from scipy.interpolate import make_interp_spline
from scipy.integrate import simpson
sys.path.insert(0, str(Path(__file__).resolve().parent))
import exgc165_bag as B5
import exgc168 as E

RK = np.arange(0.0, 90.1, 5.0)
T = 0.5


def prof(vals, r):
    s = make_interp_spline(RK, vals, k=3, bc_type=([(1, 0.0)], [(1, 0.0)]))
    th = np.where(r <= 90, s(np.minimum(r, 90)), np.pi)
    return np.clip(th, np.pi / 64, np.pi), np.where(r <= 90, s(np.minimum(r, 90), 1), 0.0)


out = {}
for n in (12, 14):
    X = json.loads((E.D / f'exgc168_slab_n{n}.json').read_text())
    Zs, Vs = E.tables(n)
    minf = 2 * T * np.sin(np.pi / (2 * n))
    vals, rho = np.array(X['vals']), X['rho']
    r = np.linspace(1e-6, 90, 4801)
    th, dth = prof(vals, r)
    field = simpson(4 * np.pi * r ** 2 * n * (Vs(th) + rho * 0.5 * Zs(th) * dth ** 2), x=r)
    rr = np.linspace(0.1, 90 * 1.3 + 25 / minf, 2400)
    e0 = B5.dirac_e0(rr, 2 * T * np.sin(prof(vals, rr)[0] / (2 * n)), minf)
    out[str(n)] = dict(B=1 - (8 * e0 + field) / (8 * minf), B_engine=X['B'])
    print(n, out[str(n)])
(E.D / 'exgc168_recompute.json').write_text(json.dumps(out, indent=1))
