"""EX-GC69: field generation and force normalisation before another pair calibration (Codex 68 review, items 1-2).
69A static source normalisation: shift charge sum(j_x) against energy x velocity, with the lapse charge sum(q), for P and
PN2, nominal and boosted preparations, V = 0.1-0.3, both grids. 69B pair runs with a boosted preparation (the rest packet's
momentum distribution Lorentz-boosted mode by mode) and a width scan of the nominal preparation. Plan: spec/EX-GC69_plan.md.
EXPLORATORY. Our construction; not LaViolette's Model G and not Chain Theory."""
import json, sys, time, platform
from pathlib import Path
import numpy as np
sys.path.insert(0, str(Path(__file__).resolve().parent))
import exgc51 as G, exgc52 as S, exgc53 as T53, exgc66 as Q66, exgc67 as E67

ROOT = Path(__file__).resolve().parents[1]; OUT = ROOT / "results" / "EX-GC69"; E67.OUT = OUT


def packet_boost(n, m, x0, sigma, V, chi=(1, 0, 0, 0)):
    """rest Gaussian (width sigma, k centred at 0) boosted along x mode by mode: amplitude at lattice momentum K is
    sqrt(E_r/E) g(k_r), with k_r = gamma (K_x - V E), E_r = gamma (E - V K_x), E the lattice dispersion (approximate)."""
    k = 2 * np.pi * np.fft.fftfreq(n); K = np.stack(np.meshgrid(k, k, k, indexing="ij"), -1)
    Sx = np.sin(K); E = G.disp(K, 1.0, m, 0.0); gam = 1 / np.sqrt(1 - V * V)
    h = np.einsum("...j,jab->...ab", Sx, np.array(G.AL)) + m * G.BE; P = 0.5 * (np.eye(4) + h / E[..., None, None])
    kr = K.copy(); kr[..., 0] = gam * (K[..., 0] - V * E); Er = gam * (E - V * K[..., 0])
    g = np.sqrt(np.clip(Er, 0, None) / E) * np.exp(-np.sum(kr ** 2, -1) * sigma ** 2 / 2) * np.exp(-1j * (K @ np.asarray(x0, float)))
    a = P @ np.asarray(chi, complex); a = a / np.linalg.norm(a, axis=-1, keepdims=True) * g[..., None]
    psi = np.fft.ifftn(a, axes=(0, 1, 2))
    for ax in range(3):
        sl = [slice(None)] * 4; sl[ax] = 0; psi[tuple(sl)] = 0; sl[ax] = -1; psi[tuple(sl)] = 0
    w = np.abs(g) ** 2; w = w / w.sum(); return psi / np.linalg.norm(psi), K, w


def make(V, g, prep, sig=None):
    n, m, sep = g["n"], g["m"], g["sep"]; sig = g["sig"] if sig is None else sig; c = n // 2
    if prep == "boost":
        f = lambda y: packet_boost(n, m, (c, y, c), sig, V)[0]
    else:
        k0 = np.sign(V) * S.k_for_v(abs(V), m, 0.0); f = lambda y: S.packet_k(n, m, 0.0, (c, y, c), sig, (k0, 0, 0))[0]
    return f(c - sep // 2), f(c + sep - sep // 2), c


def setup_factory(prep, sig=None):
    def setup(V, kscale, g):
        p1, p2, c = make(V, g, prep, sig); n, m = g["n"], g["m"]; s0 = g["sig"] if sig is None else sig
        p0, _, _ = S.packet_k(n, m, 0.0, (c, c - g["sep"] // 2, c), s0, (0, 0, 0))
        kap = kscale * 4 * np.pi * g["sep"] * 0.01 / float(G.charge(p0, np.ones((n, n, n)), m, 0.0).sum())
        return p1, p2, kap, m, c
    return setup


def statics(V, grid, prep, kscale=0.5):
    """t = 0 charges for one packet of the pair, in the pair's own initial N (and at N = 1)."""
    g = E67.GRID[grid]; n, m = g["n"], g["m"]; p1, p2, c = make(V, g, prep); _, _, kap, _, _ = setup_factory(prep)(V, kscale, g)
    f, gg, info = S.initial_field([p1, p2], [m, m], 0.0, kap, n, c, V); N = G.Nf(f); one = np.ones((n, n, n)); z = np.zeros((3, n, n, n))
    out = dict(V=V, grid=grid, prep=prep)
    X = np.arange(n, dtype=float)[:, None, None, None]
    for lab, NN in (("flat", one), ("well", N)):
        H = G.Hm(p1, NN, m, 0.0); E = float(np.real(np.vdot(p1, H)))
        xE = np.real(np.sum(p1.conj() * H, -1))                       # energy density (site share of <H>)
        vx = float(2 * np.real(np.vdot(p1, X * (-1j * H))))           # d<x>/dt
        # centre-of-energy velocity: d/dt sum x e(x) / E, by a short exact-in-dt RK4 step
        def rk(p, dt=1e-3):
            k1 = -1j * G.Hm(p, NN, m, 0.0); k2 = -1j * G.Hm(p + dt / 2 * k1, NN, m, 0.0); k3 = -1j * G.Hm(p + dt / 2 * k2, NN, m, 0.0); k4 = -1j * G.Hm(p + dt * k3, NN, m, 0.0)
            return p + dt / 6 * (k1 + 2 * k2 + 2 * k3 + k4)
        def xe(p):
            return float(np.sum(np.arange(n)[:, None, None] * np.real(np.sum(p.conj() * G.Hm(p, NN, m, 0.0), -1))))
        pp, pm = rk(p1, 1e-3), rk(p1, -1e-3); vE = (xe(pp) - xe(pm)) / 2e-3 / E
        q = float(G.charge(p1, NN, m, 0.0).sum()); jP = float(T53.link_P(p1)[0].sum()); jW = float(Q66.coupling(p1, NN, m, z, "PN2")[1][0].sum())
        out[lab] = dict(E=E, q=q, jP=jP, jPN2=jW, v_x=vx, v_E=vE)
    return out


L4, L426 = 4.0, 4.26
JOBS = {  # boosted preparation, base, kappa0/2, PN2
    "B_L4_2": (0.2, 4.0, "boost", None), "B_L4_3": (0.3, 4.0, "boost", None), "B_L0_2": (0.2, 0.0, "boost", None),
    "B_L0_3": (0.3, 0.0, "boost", None), "B_L426_2": (0.2, 4.26, "boost", None),
    # width scan, nominal preparation, PN2 lambda = 4, V = 0.2 and own rests
    "S4_L4_2": (0.2, 4.0, "nom", 4.0), "S4_L4_0": (0.0, 4.0, "nom", 4.0), "S65_L4_2": (0.2, 4.0, "nom", 6.5), "S65_L4_0": (0.0, 4.0, "nom", 6.5)}


if __name__ == "__main__":
    OUT.mkdir(parents=True, exist_ok=True); job = sys.argv[1]; t0 = time.time()
    if job == "statics":
        res = {f"{gr}_{pr}_{V}": statics(V, gr, pr) for gr in ("base", "fine") for pr in ("nom", "boost") for V in (0.1, 0.2, 0.3)}
        res["rest_base"] = statics(0.0, "base", "nom"); res["rest_fine"] = statics(0.0, "fine", "nom")
    else:
        V, lam, prep, sig = JOBS[job]; E67.setup = setup_factory(prep, sig)
        if sig is not None:
            E67.GRID = {**E67.GRID, "base": {**E67.GRID["base"], "sig": sig}}
        res = E67.run_pair(V, "PN2", 0.5, lam, "base"); res.update(prep=prep, sig=sig if sig else 5.0)
    res["_meta"] = dict(wall_s=time.time() - t0, platform=platform.platform(), python=platform.python_version(), numpy=np.__version__)
    (OUT / f"EX-GC69_{job}.json").write_text(json.dumps(res, indent=1, default=float))
