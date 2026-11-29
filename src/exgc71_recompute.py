"""EX-GC71 recomputation -> results/EX-GC71/recompute.json. F1 by explicit design matrix (full window and t >= 2) for every R,
slope and lambda*; lambda*_GR by a second path (radial quadrature in u = |k - k0| with angle integration, not the 3D lattice
sum). Shared: records, builders, evolve, run_pair, k_for_v. EXPLORATORY. Our construction; not LaViolette's Model G and not
Chain Theory."""
import json, sys
from pathlib import Path
import numpy as np
sys.path.insert(0, str(Path(__file__).resolve().parent))
import exgc52 as S
ROOT = Path(__file__).resolve().parents[1]; OUT = ROOT / "results" / "EX-GC71"; L = lambda k: json.loads((OUT / f"EX-GC71_{k}.json").read_text())
def F1(k, tmin):
    r = L(k)["runs"]; t = np.array(r["pair"]["t"]); y = np.array([a[0] - b[0] for a, b in zip(r["pair"]["Py"], r["one"]["Py"])]); m = t >= tmin - 1e-9
    return float(np.linalg.lstsq(np.stack([np.ones(m.sum()), t[m], t[m] ** 2], 1), y[m], rcond=None)[0][1])
def lamGR_radial(m, sig, V):
    k0 = S.k_for_v(V, m, 0.0); u, wu = np.polynomial.legendre.leggauss(200); u = (u + 1) * 3 / sig; wu = wu * 3 / sig
    c, wc = np.polynomial.legendre.leggauss(64); U, C = np.meshgrid(u, c, indexing="ij"); W = np.outer(wu, wc) * U ** 2 * np.exp(-U ** 2 * sig ** 2)
    kx = k0 + U * C; k2 = k0 ** 2 + U ** 2 + 2 * k0 * U * C; E = np.sqrt(m * m + k2)
    Et = (W * E).sum(); J = (W * kx).sum(); Q = (W * (E + k2 / E)).sum(); v = J / Et; return float(4 * Q * v / (J * (1 + v * v)))
out = {}
for tmin in (0.0, 2.0):
    rows = {}
    for k in ("m045", "m08", "m10"):
        F0 = F1(f"{k}_0", tmin); R4 = F1(f"{k}_L4", tmin) / F0 / np.sqrt(0.96); R426 = F1(f"{k}_L426", tmin) / F0 / np.sqrt(0.96); sl = (R426 - R4) / 0.26
        rows[k] = dict(R4=R4, slope=sl, lam_star=4 + (R4 - 1) / abs(sl))
    out[f"tmin_{tmin}"] = rows
out["lam_GR_radial"] = {k: lamGR_radial(m, s, 0.2) for k, (m, s) in dict(s4=(0.6, 4), s5=(0.6, 5), s65=(0.6, 6.5), m045=(0.45, 5), m08=(0.8, 5), m10=(1.0, 5)).items()}
st = L("statics"); out["lam_GR_diff"] = {k: out["lam_GR_radial"][k] - st[k]["lam_GR"] for k in out["lam_GR_radial"]}
out = json.loads(json.dumps(out, default=float)); (OUT / "recompute.json").write_text(json.dumps(out, indent=1)); print(json.dumps(out, indent=1))
