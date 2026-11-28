"""EX-GC68: complete the lambda* = 4.26 calibration (PN2 at lambda = 4 and 4.26 on the base and the 2/3-finer lattice) and
isolate the speed dependence (PN2 fixed, lambda = 0, 4, 4.26 at V = 0.1, 0.2, 0.3, with the free packet's measured velocity
and spread). Plan: spec/EX-GC68_plan.md. EXPLORATORY. Our construction; not LaViolette's Model G and not Chain Theory."""
import json, sys, time
from pathlib import Path
import numpy as np
sys.path.insert(0, str(Path(__file__).resolve().parent))
import exgc51 as G, exgc52 as S, exgc67 as E67

ROOT = Path(__file__).resolve().parents[1]; OUT = ROOT / "results" / "EX-GC68"; E67.OUT = OUT


def velocity(V, grid):
    """free packet (flat N = 1, no field): mean group velocity and spread from the packet's k-weights, and the
    instantaneous d<x>/dt = 2 Re <psi| x (-i H psi)> on the lattice (two independent paths)."""
    g = E67.GRID[grid]; n, m, sig, sep = g["n"], g["m"], g["sig"], g["sep"]; c = n // 2
    k0 = np.sign(V) * S.k_for_v(abs(V), m, 0.0)
    psi, K, w = S.packet_k(n, m, 0.0, (c, c - sep // 2, c), sig, (k0, 0, 0))
    h = 1e-6; e = np.zeros(3); e[0] = h
    vg = (G.disp(K + e, 1.0, m, 0.0) - G.disp(K - e, 1.0, m, 0.0)) / (2 * h)
    vk = float(np.sum(w * vg)); sk = float(np.sqrt(np.sum(w * vg ** 2) - vk ** 2))
    gk = float(np.sum(w / np.sqrt(np.clip(1 - vg ** 2, 1e-12, None))))          # <1/sqrt(1 - v_x^2)> over the spectrum
    p0, K0, w0 = S.packet_k(n, m, 0.0, (c, c - sep // 2, c), sig, (0, 0, 0))
    gE = float(np.sum(w * G.disp(K, 1.0, m, 0.0)) / np.sum(w0 * G.disp(K0, 1.0, m, 0.0)))   # <E>_V / <E>_0, same shape
    X = np.arange(n, dtype=float)[:, None, None, None]; N1 = np.ones((n, n, n))
    Hpsi = G.Hm(psi, N1, m, 0.0); vx = float(2 * np.real(np.vdot(psi, X * (-1j * Hpsi))) / np.vdot(psi, psi).real)
    return dict(V=V, grid=grid, k0=k0, v_k=vk, v_spread=sk, gamma_k=gk, gamma_E=gE, v_x=vx)


L4, L426 = 4.0, 4.26
JOBS = {  # part A: calibration (kappa0/2, V = 0.2, PN2)
    "PN2_L426_2": (0.2, "PN2", 0.5, L426, "base"), "PN2_L4_0": (0.0, "PN2", 0.5, L4, "base"), "PN2_L4_2": (0.2, "PN2", 0.5, L4, "base"),
    "F_PN2_L4_2": (0.2, "PN2", 0.5, L4, "fine"), "F_PN2_L426_2": (0.2, "PN2", 0.5, L426, "fine"), "F_PN2_L426_0": (0.0, "PN2", 0.5, L426, "fine"),
    # part B: speeds (base, kappa0/2, PN2 fixed)
    "PN2_L0_1": (0.1, "PN2", 0.5, 0.0, "base"), "PN2_L0_2": (0.2, "PN2", 0.5, 0.0, "base"), "PN2_L0_3": (0.3, "PN2", 0.5, 0.0, "base"),
    "PN2_L4_1": (0.1, "PN2", 0.5, L4, "base"), "PN2_L4_3": (0.3, "PN2", 0.5, L4, "base"), "PN2_L426_1": (0.1, "PN2", 0.5, L426, "base")}


if __name__ == "__main__":
    OUT.mkdir(parents=True, exist_ok=True); job = sys.argv[1]; t0 = time.time()
    if job == "vel":
        res = {f"{gr}_{V}": velocity(V, gr) for gr in ("base", "fine") for V in (0.1, 0.2, 0.3)}
    else:
        V, rule, k, lam, grid = JOBS[job]; res = E67.run_pair(V, rule, k, lam, grid)
    res["_meta"] = dict(wall_s=time.time() - t0, platform=__import__("platform").platform(), python=__import__("platform").python_version(), numpy=np.__version__)
    (OUT / f"EX-GC68_{job}.json").write_text(json.dumps(res, indent=1, default=float))
