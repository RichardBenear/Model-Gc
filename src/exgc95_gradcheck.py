"""EX-GC95 post hoc diagnostic (named in the frozen interpretation's P3-fail branch): passive response of one rest knot to a
uniform imposed lapse gradient N = 1 + g y, from the same t = 0 momentum-rate estimator (whole box), compared with the
active charge Q0 = sum dE_s/dN and with the energy E. Not scored. Our construction; not LaViolette's Model G."""
import json, sys
from pathlib import Path
import numpy as np
sys.path.insert(0, str(Path(__file__).resolve().parent))
import exgc95 as Z, exgc75 as X
out = {}
for h in (0.2, 0.15):
    G, p = Z.rest_state(h); v = np.zeros_like(p); i = (np.arange(G.n) - (G.n - 1) / 2) * h
    Y = np.meshgrid(i, i, i, indexing='ij')[1]; w = np.ones((G.n,) * 3); u = np.array([0., 1., 0.])
    q0 = Z.charge(G, p); E = float(X.dens(G, p, v)['H'].sum() * h ** 3 / X.NORM); row = dict(Q0=float(q0.sum()), E=E)
    for g in (1e-4, 5e-5):
        F = Z.force0(G, p, v, 1 + g * Y, w, u, 0.005) - Z.force0(G, p, v, np.ones_like(Y), w, u, 0.005)
        row[f'g{g}'] = dict(F=F, passive_charge=-F / g, over_Q0=-F / g / q0.sum(), over_E=-F / g / E)
    out[str(h)] = row; print(h, json.dumps(row))
(Path(Z.OUT) / 'EX-GC95_gradcheck.json').write_text(json.dumps(out, indent=1) + '\n')
