"""EX-GC74: where does the linear calculation's ~8-9% absolute force miss live? 74A at t = 0, no evolution: the exact rate of
change of the run's momentum observable <k_y> (pair minus single) under the run's full Hamiltonian (Hm + PN2 shift coupling),
(i) in the run's own initial fields and (ii) in linear fields (lattice Poisson of the flat-N sources), against 73's LAT force
formula at t = 0; at kappa0/2, /4, /8. 74B: base-geometry m = 1.0 pairs (rest and lambda = 4) at kappa0/4 and kappa0/8.
Plan: spec/EX-GC74_plan.md. EXPLORATORY. Our construction; not LaViolette's Model G and not Chain Theory."""
import json, sys, time, platform
from pathlib import Path
import numpy as np
sys.path.insert(0, str(Path(__file__).resolve().parent))
import exgc51 as G, exgc52 as S, exgc53 as T53, exgc54 as X54, exgc66 as Q66, exgc67 as E67, exgc73 as X73

ROOT = Path(__file__).resolve().parents[1]; OUT = ROOT / "results" / "EX-GC74"


def dk_dt(p, N, m, B, h=1e-4):
    """d<k_y>/dt at t = 0 under H = Hm(N) + PN2 coupling(B) (central difference, second order in h)."""
    H = lambda q: G.Hm(q, N, m, 0.0) + Q66.coupling(q, N, m, B, "PN2")[0]
    def step(q, s):   # RK4 over time s
        k1 = -1j * H(q); k2 = -1j * H(q + s / 2 * k1); k3 = -1j * H(q + s / 2 * k2); k4 = -1j * H(q + s * k3); return q + s / 6 * (k1 + 2 * k2 + 2 * k3 + k4)
    return (S.momentum(step(p, h), 1) - S.momentum(step(p, -h), 1)) / (2 * h)


def fields(ps, m, kap, lam, n, c, V, kind):
    z = np.zeros((3, n, n, n))
    if kind == "run":
        f, gg, info = S.initial_field(ps, [m] * len(ps), 0.0, kap, n, c, V); N = G.Nf(f)
        j0 = sum(Q66.coupling(p, N, m, z, "PN2")[1] for p in ps)
    else:   # linear: f = -1/2 + phi, (op_V) phi = kappa q_flat (Dirichlet 0); shift from the flat source
        one = np.ones((n, n, n)); q = sum(G.charge(p, one, m, 0.0) for p in ps)
        phi = T53.poisson(kap * q, np.zeros((n, n, n)), V); N = G.Nf(-0.5 + phi)
        j0 = sum(T53.link_P(p) for p in ps)
    B, gB = X54.initial_shift(j0, kap, lam, n, V); return N, B


def t0_force(grid, V, kscale, lam=4.0):
    g = E67.GRID[grid]; n = g["n"]; p1, p2, kap, m, c = E67.setup(V, kscale, g); out = dict(kappa=kap)
    for kind in ("run", "lin"):
        Np, Bp = fields([p1, p2], m, kap, lam, n, c, V, kind); N1, B1 = fields([p1], m, kap, lam, n, c, V, kind)
        out[kind] = dk_dt(p1, Np, m, Bp) - dk_dt(p1, N1, m, B1)
    FL, FS, _ = X73.force_history(grid, V, "LAT", [0.0]); out["formula_LAT"] = float(FL[0] * kscale / 0.5 + lam * FS[0] * kscale / 0.5)   # 73 kernels at kappa0/2, scaled
    return out


JOBS = {"m10_0_k4": (0.0, 4.0, "m10", 0.25), "m10_L4_k4": (0.2, 4.0, "m10", 0.25), "m10_0_k8": (0.0, 4.0, "m10", 0.125), "m10_L4_k8": (0.2, 4.0, "m10", 0.125)}


if __name__ == "__main__":
    OUT.mkdir(parents=True, exist_ok=True); job = sys.argv[1]; t0 = time.time()
    if job == "t0":
        res = {f"{grid}_{V}_{ks}": t0_force(grid, V, ks) for grid in ("m10",) for V in (0.0, 0.2) for ks in (0.5, 0.25, 0.125)}
        g = E67.GRID["m10"]; n = g["n"]; p1, p2, kap, m, c = E67.setup(0.2, 0.5, g); Np, Bp = fields([p1, p2], m, kap, 4.0, n, c, 0.2, "run")
        a, b = dk_dt(p1, Np, m, Bp, 1e-4), dk_dt(p1, Np, m, Bp, 5e-4); res["C1"] = dict(h1e4=a, h5e4=b, rel=abs(b / a - 1))
    else:
        V, lam, grid, ks = JOBS[job]; res = E67.run_pair(V, "PN2", ks, lam, grid)
    res["_meta"] = dict(wall_s=time.time() - t0, platform=platform.platform(), python=platform.python_version(), numpy=np.__version__)
    (OUT / f"EX-GC74_{job}.json").write_text(json.dumps(res, indent=1, default=float))
