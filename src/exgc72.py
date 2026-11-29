"""EX-GC72: does the pair calibration lambda* head to 4 as packet stress shrinks? Low-stress packets in the 1.5x larger
(fine) geometry of 67/68 (n = 73, sigma = 7.5, separation 21, T = 12) at m = 0.8 and 1.2, plus brackets of 71's two
extrapolated crossings (m = 0.45 at lambda = 4.7, m = 1.0 at 3.9) and a half time step check of the heavy packet's sign.
R is normalised by each packet's measured centre-of-energy velocity (primary) and by nominal V (secondary). Plan:
spec/EX-GC72_plan.md. EXPLORATORY. Our construction; not LaViolette's Model G and not Chain Theory."""
import json, sys, time, platform
from pathlib import Path
import numpy as np
sys.path.insert(0, str(Path(__file__).resolve().parent))
import exgc51 as G, exgc52 as S, exgc67 as E67, exgc71 as E71   # E71 registers the base-geometry mass grids

ROOT = Path(__file__).resolve().parents[1]; OUT = ROOT / "results" / "EX-GC72"
E67.GRID["f08"] = dict(E67.GRID["fine"], m=0.8); E67.GRID["f12"] = dict(E67.GRID["fine"], m=1.2)


def vE_Pi(grid, V=0.2):
    """flat-N centre-of-energy velocity of the moving packet and the rest stress fraction Pi = sum q / E - 1."""
    g = E67.GRID[grid]; n = g["n"]; p1, p2, kap, m, c = E67.setup(V, 0.5, g); N = np.ones((n, n, n)); H = lambda p: G.Hm(p, N, m, 0.0)
    def rk(p, dt):
        k1 = -1j * H(p); k2 = -1j * H(p + dt / 2 * k1); k3 = -1j * H(p + dt / 2 * k2); k4 = -1j * H(p + dt * k3); return p + dt / 6 * (k1 + 2 * k2 + 2 * k3 + k4)
    E = float(np.real(np.vdot(p1, H(p1)))); xe = lambda p: float(np.sum(np.arange(n)[:, None, None] * np.real(np.sum(p.conj() * H(p), -1))))
    vE = (xe(rk(p1, 1e-3)) - xe(rk(p1, -1e-3))) / 2e-3 / E
    p0, _, _ = S.packet_k(n, m, 0.0, (c, c, c), g["sig"], (0, 0, 0)); E0 = float(np.real(np.vdot(p0, H(p0))))
    return dict(m=m, sig=g["sig"], vE=vE, Pi=float(G.charge(p0, N, m, 0.0).sum()) / E0 - 1, lam_GR=E71.lam_GR(m, g["sig"], V)["lam_GR"])


def statics():
    out = {k: vE_Pi(k) for k in ("base", "m045", "m08", "m10", "fine", "f08", "f12")}
    for k in ("base", "fine", "f08", "f12"):      # C1: midpoint depth of each rest pair
        g = E67.GRID[k]; p1, p2, kap, m, c = E67.setup(0.0, 0.5, g); f, gg, info = S.initial_field([p1, p2], [m, m], 0.0, kap, g["n"], c, 0.0)
        out[k]["phi_mid"] = float(1 - G.Nf(f)[c, c, c])
    return out


JOBS = {"f12_0": (0.0, 4.0, "f12", 0.1), "f12_L4": (0.2, 4.0, "f12", 0.1), "f12_L37": (0.2, 3.7, "f12", 0.1),
        "f08_0": (0.0, 4.0, "f08", 0.1), "f08_L4": (0.2, 4.0, "f08", 0.1),
        "m045_L47": (0.2, 4.7, "m045", 0.1), "m10_L39": (0.2, 3.9, "m10", 0.1),
        "m10_0_dt05": (0.0, 4.0, "m10", 0.05), "m10_L4_dt05": (0.2, 4.0, "m10", 0.05)}


if __name__ == "__main__":
    OUT.mkdir(parents=True, exist_ok=True); job = sys.argv[1]; t0 = time.time()
    if job == "statics":
        res = statics()
    else:
        V, lam, grid, dt = JOBS[job]; res = E67.run_pair(V, "PN2", 0.5, lam, grid, dt)
    res["_meta"] = dict(wall_s=time.time() - t0, platform=platform.platform(), python=platform.python_version(), numpy=np.__version__)
    (OUT / f"EX-GC72_{job}.json").write_text(json.dumps(res, indent=1, default=float))
