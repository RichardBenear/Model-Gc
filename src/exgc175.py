"""EX-GC175: do composite (condensate) bosons cancel the fermion's uniform-shear vacuum term?

EXPLORATORY desk check, our construction. Plan: spec/EX-GC175_plan.md.

4D Euclidean L^4 lattice, naive Dirac fermion (antiperiodic), NJL interaction
-(g/2)[(psibar psi)^2 + (psibar i g5 psi)^2] via auxiliary sigma, pi.
Uniform volume-preserving shear t = (e^eps, e^-eps, 1, 1).

  mean field   V(sigma) = sigma^2/(2g) - 2 <ln(E^2+sigma^2)>,  gap 1/g = 4 <1/(E^2+sigma^2)>
  free bosons  F_B = 4 * (1/2) <ln(E^2+sigma^2)>    (GC174X-type: four real scalars on the fermion's operator)
  composites   F_RPA = (1/2V) [sum_q ln K_sigma(q) + sum_{q!=0} ln K_pi(q)]

Run: python src/exgc175.py   (writes results/EX-GC175/results.json)
"""
import json
import os
import platform
import sys
import time

import numpy as np
from scipy.optimize import brentq

ND = 4          # dimensions
DG = 4          # Dirac components


def grid(L):
    k = 2 * np.pi * (np.arange(L) + 0.5) / L          # antiperiodic fermion momenta
    return np.meshgrid(*([k] * ND), indexing="ij")


def amps(K, t):
    return [t[m] * np.sin(K[m]) for m in range(ND)]


def E2(a):
    return sum(x * x for x in a)


def solve_gap(e2, g):
    f = lambda s: DG * np.mean(1.0 / (e2 + s * s)) - 1.0 / g
    if f(1e-12) <= 0:
        return 0.0
    return brentq(f, 1e-12, 50.0, xtol=1e-15, rtol=1e-15)


def v_mf(e2, g, s):
    return s * s / (2 * g) - (DG / 2) * np.mean(np.log(e2 + s * s))


def corr(f, h):
    """C[m] = sum_n f[n] h[n+m] (real f, h) by FFT."""
    return np.real(np.fft.ifftn(np.conj(np.fft.fftn(f)) * np.fft.fftn(h)))


def kernels(a, s, g):
    V = a[0].size
    D = E2(a) + s * s
    f0 = 1.0 / D
    c00 = corr(f0, f0)
    caa = sum(corr(x * f0, x * f0) for x in a)
    ks = 1.0 / g + DG * (s * s * c00 - caa) / V
    kp = 1.0 / g - DG * (s * s * c00 + caa) / V
    return ks, kp


def f_rpa(a, s, g):
    ks, kp = kernels(a, s, g)
    V = ks.size
    mask = np.ones(ks.shape, bool)
    mask[(0,) * ND] = False
    # only the Goldstone pi(q=0) zero mode is dropped; sigma(q=0) is massive and kept
    if ks.min() <= 0 or kp[mask].min() <= 0:
        raise RuntimeError("non-positive fluctuation kernel")
    return 0.5 * (np.log(ks).sum() + np.log(kp[mask]).sum()) / V, ks, kp


def energies(K, eps, g, s_fixed=None):
    t = [np.exp(eps), np.exp(-eps), 1.0, 1.0]
    a = amps(K, t)
    e2 = E2(a)
    s = solve_gap(e2, g)
    sf = s if s_fixed is None else s_fixed
    out = {
        "sigma": s,
        "F_mf": v_mf(e2, g, s),                                   # relaxed mean field
        "F_f_fixed": -(DG / 2) * np.mean(np.log(e2 + sf * sf)),  # fermion log at fixed sigma
        "F_B_fixed": 4 * 0.5 * np.mean(np.log(e2 + sf * sf)),    # four free scalars, same operator
    }
    out["F_rpa"], ks, kp = f_rpa(a, s, g)
    out["Kpi0_rel"] = abs(kp[(0,) * ND]) / (1.0 / g)
    return out


def curv(F0, Fh, F2h, h):
    """d2F/deps2 at 0 for an even function, Richardson from h and 2h."""
    d1 = 2 * (Fh - F0) / h ** 2
    d2 = 2 * (F2h - F0) / (2 * h) ** 2
    return (4 * d1 - d2) / 3, d1


def run(L, ratio, h=0.01):
    K = grid(L)
    e20 = E2(amps(K, [1.0] * ND))
    gc = 1.0 / (DG * np.mean(1.0 / e20))
    g = ratio * gc
    r0 = energies(K, 0.0, g)
    s0 = r0["sigma"]
    rs = [r0, energies(K, h, g, s0), energies(K, 2 * h, g, s0)]
    out = {"L": L, "g_over_gc": ratio, "g": g, "g_c": gc, "sigma0": s0,
           "Kpi0_rel": max(r["Kpi0_rel"] for r in rs)}
    for key in ("F_mf", "F_f_fixed", "F_B_fixed", "F_rpa"):
        c, c1 = curv(rs[0][key], rs[1][key], rs[2][key], h)
        out["c_" + key[2:]] = c
        out["c_" + key[2:] + "_h_only"] = c1
    out["control_rel"] = abs(out["c_B_fixed"] + out["c_f_fixed"]) / abs(out["c_f_fixed"])
    out["R"] = out["c_rpa"] / (-out["c_mf"])
    out["R_fixed"] = out["c_rpa"] / (-out["c_f_fixed"])
    return out


def main():
    t0 = time.time()
    rows = []
    for L in (12, 16):
        for ratio in (1.05, 1.2, 1.5, 2.0):
            r = run(L, ratio)
            rows.append(r)
            print(f"L={L:2d} g/gc={ratio:4.2f} sigma0={r['sigma0']:.5f} c_mf={r['c_mf']:+.6e} "
                  f"c_rpa={r['c_rpa']:+.6e} R={r['R']:+.4f} R_fixed={r['R_fixed']:+.4f} "
                  f"ctrl={r['control_rel']:.1e} Kpi0={r['Kpi0_rel']:.1e}", flush=True)
    wall = time.time() - t0
    res = {"study": "EX-GC175", "rows": rows, "wall_s": wall,
           "platform": {"python": sys.version.split()[0], "numpy": np.__version__,
                        "os": platform.platform()}}
    os.makedirs("results/EX-GC175", exist_ok=True)
    with open("results/EX-GC175/results.json", "w") as fh:
        json.dump(res, fh, indent=1)
    print(f"wall {wall:.1f} s")


if __name__ == "__main__":
    main()
