"""EX-GC133 Stage B post hoc: continuum torus-shape (Casimir) term for the same flavours.  Method of images:
per scalar copy, shape part of ln det(-Lap+m^2) = -sum_{w!=0} e^{-m r}(1+m r)/(2 pi r^3), r = |B w|; a Hodge DK
flavour in 3D = 8 scalar copies, W = -sum_k ln det, so W_shape = +8 sum_w e^{-mr}(1+mr)/(2 pi r^3).
K = same six-strain LS curvature of PV-weighted W_shape / V as the scorer.  CVM, our construction."""
import json, os, sys, itertools
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
import exgc133b as E, exgc133b_run as D


def Wshape(L, e, ch, m, nmax=6):
    B = L * E.strain(e, ch); w = np.array([v for v in itertools.product(range(-nmax, nmax + 1), repeat=3) if any(v)], float)
    r = np.linalg.norm(w @ B.T, axis=1); return 8 * np.sum(np.exp(-m * r) * (1 + m * r) / (2 * np.pi * r ** 3))


def main():
    out = {}
    for L in (8, 10):
        for ch in D.CHS:
            y = [sum(c * (Wshape(L, e, ch, m) - Wshape(L, 0, ch, m)) for c, m in zip(D.C, D.MS)) / L ** 3 for e in D.EPS]
            out[f"L{L}|{ch}"] = D.curv(y)
    print(out); json.dump(out, open(os.path.join(D.OUT, "EX-GC133B_casimir.json"), "w"), indent=1)


if __name__ == "__main__":
    main()
