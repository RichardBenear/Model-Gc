"""EX-GC74 post hoc (not registered): box-size dependence of the exact t = 0 force in linear fields, base m = 1.0 packets
(same width, separation, kappa0/8, V = 0 and 0.2) in boxes n = 49, 73, 97, against 73's free-space LAT formula.
EXPLORATORY. Our construction; not LaViolette's Model G and not Chain Theory."""
import json, sys, time
import numpy as np
import exgc74 as E, exgc67 as E67
out = {}; t0 = time.time()
for n in (49, 73, 97):
    E67.GRID[f"m10n{n}"] = dict(E67.GRID["m10"], n=n)
    for V in (0.0, 0.2):
        g = E67.GRID[f"m10n{n}"]; p1, p2, kap, m, c = E67.setup(V, 0.125, g)
        Np, Bp = E.fields([p1, p2], m, kap, 4.0, n, c, V, "lin"); N1, B1 = E.fields([p1], m, kap, 4.0, n, c, V, "lin")
        out[f"n{n}_{V}"] = dict(lin=E.dk_dt(p1, Np, m, Bp) - E.dk_dt(p1, N1, m, B1), kappa=kap); print(n, V, out[f"n{n}_{V}"], flush=True)
out["_meta"] = dict(wall_s=time.time() - t0); (E.OUT / "EX-GC74_box_posthoc.json").write_text(json.dumps(out, indent=1, default=float))
