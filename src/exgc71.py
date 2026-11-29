"""EX-GC71: is the lambda offset the packets' own stress? GR's source balance for a free (unbound) wave packet, from its
momentum distribution with the continuum dispersion: J = sum w k_x, Q = sum w (E + k^2/E) (T^00 + T^ii per mode), E = sum w E.
GR's co-moving pair ratio is 1 only when J (1 + v^2) = Q v (dust / bound bodies); for a packet with internal momentum spread
it is not, and 69's static relation lambda* = 4/eta then gives GR's own lambda*_GR = 4/eta_c. 71A computes lambda*_GR and
the lattice stress fraction Pi = sum q / E - 1; 71B is a held-out mass scan (m = 0.45, 0.8, 1.0 at sigma = 5) of the pair
lambda*. Plan: spec/EX-GC71_plan.md. EXPLORATORY. Our construction; not LaViolette's Model G and not Chain Theory."""
import json, sys, time, platform
from pathlib import Path
import numpy as np
sys.path.insert(0, str(Path(__file__).resolve().parent))
import exgc51 as G, exgc52 as S, exgc67 as E67

ROOT = Path(__file__).resolve().parents[1]; OUT = ROOT / "results" / "EX-GC71"
BASE = E67.GRID["base"]
MASS = {"m045": 0.45, "m08": 0.8, "m10": 1.0}
for k, m in MASS.items():
    E67.GRID[k] = dict(BASE, m=m)


def lam_GR(m, sig, V, nk=121):
    """GR's source-balance lambda* for the nominal packet (Gaussian |psi_k|^2 = exp(-|k - k0|^2 sigma^2), continuum dispersion)."""
    k0 = S.k_for_v(V, m, 0.0); k = np.linspace(-np.pi, np.pi, nk, endpoint=False); kx, ky, kz = np.meshgrid(k, k, k, indexing="ij")
    w = np.exp(-((kx - k0) ** 2 + ky ** 2 + kz ** 2) * sig ** 2); k2 = kx ** 2 + ky ** 2 + kz ** 2; E = np.sqrt(m * m + k2)
    Et = float((w * E).sum()); J = float((w * kx).sum()); Q = float((w * (E + k2 / E)).sum()); v = J / Et
    eta = J * (1 + v * v) / (Q * v); return dict(lam_GR=4 / eta, eta_c=eta, v=v, Q_over_E=Q / Et)


def stress_fraction(m, sig, n=49):
    c = n // 2; p, _, _ = S.packet_k(n, m, 0.0, (c, c, c), sig, (0, 0, 0)); N = np.ones((n, n, n))
    E = float(np.real(np.vdot(p, G.Hm(p, N, m, 0.0)))); q = float(G.charge(p, N, m, 0.0).sum()); return dict(E=E, Pi=q / E - 1)


def statics():
    rows = {"s4": (0.6, 4.0), "s5": (0.6, 5.0), "s65": (0.6, 6.5), "m045": (0.45, 5.0), "m08": (0.8, 5.0), "m10": (1.0, 5.0)}
    out = {k: dict(m=m, sig=s, **lam_GR(m, s, 0.2), **stress_fraction(m, s)) for k, (m, s) in rows.items()}
    out["fine"] = dict(m=0.4, sig=7.5, **lam_GR(0.4, 7.5, 0.2))
    for V in (0.1, 0.3):
        out[f"s5_V{V}"] = dict(m=0.6, sig=5.0, **lam_GR(0.6, 5.0, V))
    return out


JOBS = {}
for k in MASS:
    JOBS[f"{k}_0"] = (0.0, 4.0, k); JOBS[f"{k}_L4"] = (0.2, 4.0, k); JOBS[f"{k}_L426"] = (0.2, 4.26, k)


if __name__ == "__main__":
    OUT.mkdir(parents=True, exist_ok=True); job = sys.argv[1]; t0 = time.time()
    if job == "statics":
        res = statics()
    else:
        V, lam, grid = JOBS[job]; res = E67.run_pair(V, "PN2", 0.5, lam, grid)
    res["_meta"] = dict(wall_s=time.time() - t0, platform=platform.platform(), python=platform.python_version(), numpy=np.__version__)
    (OUT / f"EX-GC71_{job}.json").write_text(json.dumps(res, indent=1, default=float))
