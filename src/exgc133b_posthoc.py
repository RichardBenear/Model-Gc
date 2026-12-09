"""EX-GC133 Stage B post hoc: total (not per-volume) PV uniform-strain curvature on the regular lattice at L 6-12,
diag, strain +-0.05, with the continuum Casimir total for comparison.  CVM, our construction."""
import sys, os, json; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np, exgc133b as E, exgc133b_run as D, exgc133b_casimir as Cs
from concurrent.futures import ProcessPoolExecutor


def one(L):
    U = E.grid_u(L); out = []
    for e in (-0.05, 0, 0.05):
        B = L * E.strain(e, "diag"); cx = E.complex_for("R", U, L, B); Ms, ds, _ = E.operators(cx, B)
        W = E.W_fast(Ms, ds, D.MS); out.append(np.array([W[m] for m in D.MS]))
    Kt = (out[0] + out[2] - 2 * out[1]) / 0.05 ** 2
    cas = [(Cs.Wshape(L, 0.05, "diag", m) + Cs.Wshape(L, -0.05, "diag", m) - 2 * Cs.Wshape(L, 0, "diag", m)) / 0.05 ** 2 for m in D.MS]
    return dict(L=L, total_per_flavour=Kt.tolist(), PV_total=float(D.C @ Kt), PV_per_volume=float(D.C @ Kt) / L ** 3, casimir_PV_total=float(D.C @ np.array(cas)))


if __name__ == "__main__":
    with ProcessPoolExecutor(4) as ex: res = list(ex.map(one, (6, 8, 10, 12)))
    json.dump(res, open(os.path.join(D.OUT, "EX-GC133B_posthoc.json"), "w"), indent=1); print(res)
