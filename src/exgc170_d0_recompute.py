"""EX-GC170 D0 recomputation path: bag ratio at the committed N = 8 optimum of rings 4, 10, 16 with a different spline
routine, Simpson integration and the shooting level solver (GC168 recompute path; shares the tables and the solver
module with the engine). -> results/EX-GC170/d0_recompute.json. Our construction."""
import json, sys
from pathlib import Path
import numpy as np
from scipy.interpolate import make_interp_spline
from scipy.integrate import simpson
sys.path.insert(0, str(Path(__file__).resolve().parent))
import exgc165_bag as B5
import exgc170_d0 as E

RK = np.arange(0.0, 90.1, 5.0)
T = 0.5


def prof(vals, r):
    s = make_interp_spline(RK, vals, k=3, bc_type=([(1, 0.0)], [(1, 0.0)]))
    th = np.where(r <= 90, s(np.minimum(r, 90)), np.pi)
    return np.clip(th, np.pi / 64, np.pi), np.where(r <= 90, s(np.minimum(r, 90), 1), 0.0)


out = {}
for n in (4, 10, 16):
    S = json.loads((E.D / f'd0_search_n{n}.json').read_text())
    row = S['rows'][0]
    Zs, Vs = E.tables(n)
    minf = 2 * T * np.sin(np.pi / (2 * n))
    vals, rho = np.array(row['vals']), row['rho']
    r = np.linspace(1e-6, 90, 4801)
    th, dth = prof(vals, r)
    field = simpson(4 * np.pi * r ** 2 * n * (Vs(th) + rho * 0.5 * Zs(th) * dth ** 2), x=r)
    rr = np.linspace(0.1, 90 * 1.3 + 25 / minf, 2400)
    e0 = B5.dirac_e0(rr, 2 * T * np.sin(prof(vals, rr)[0] / (2 * n)), minf)
    out[str(n)] = dict(ratio=(8 * e0 + field) / (8 * minf), ratio_engine=row['ratio'])
    print(n, out[str(n)])
(E.D / 'd0_recompute.json').write_text(json.dumps(out, indent=1))
