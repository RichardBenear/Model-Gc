"""EX-GC72 recomputation -> results/EX-GC72/recompute.json. F1 by explicit design matrix (full window and t >= 2) for every R,
slope and lambda*, both normalisations; v_E by a second path (energy-centroid displacement over t = 1 of free evolution, not
the t = 0 derivative). Shared: records, builders, Hm. EXPLORATORY. Our construction; not LaViolette's Model G and not Chain
Theory."""
import json, sys
from pathlib import Path
import numpy as np
sys.path.insert(0, str(Path(__file__).resolve().parent))
ROOT = Path(__file__).resolve().parents[1]; J = lambda d, k: json.loads((ROOT / "results" / d / f"{d}_{k}.json").read_text())
def F1(d, k, tmin):
    r = J(d, k)["runs"]; t = np.array(r["pair"]["t"]); y = np.array([a[0] - b[0] for a, b in zip(r["pair"]["Py"], r["one"]["Py"])]); m = t >= tmin - 1e-9
    return float(np.linalg.lstsq(np.stack([np.ones(m.sum()), t[m], t[m] ** 2], 1), y[m], rcond=None)[0][1])
import exgc72 as E, exgc51 as G
def vE_disp(grid, T=1.0, dt=0.02):
    g = E.E67.GRID[grid]; n = g["n"]; p, _, _, m, c = E.E67.setup(0.2, 0.5, g); N = np.ones((n, n, n)); H = lambda q: G.Hm(q, N, m, 0.0)
    xe = lambda q: float(np.sum(np.arange(n)[:, None, None] * np.real(np.sum(q.conj() * H(q), -1)))) / float(np.real(np.vdot(q, H(q))))
    x0 = xe(p)
    for _ in range(int(round(T / dt))):
        k1 = -1j * H(p); k2 = -1j * H(p + dt / 2 * k1); k3 = -1j * H(p + dt / 2 * k2); k4 = -1j * H(p + dt * k3); p = p + dt / 6 * (k1 + 2 * k2 + 2 * k3 + k4)
    return (xe(p) - x0) / T
st = J("EX-GC72", "statics"); vd = {k: vE_disp(k) for k in ("fine", "f08", "f12")}; out = {"vE_disp": vd, "vE_diff": {k: vd[k] - st[k]["vE"] for k in vd}}
s = np.sqrt(0.96)
for tmin in (0.0, 2.0):
    o = {}
    for norm in ("E", "nom"):
        ff = lambda g: s / np.sqrt(1 - vd[g] ** 2) if norm == "E" else 1.0
        r0 = F1("EX-GC72", "f12_0", tmin); R4 = F1("EX-GC72", "f12_L4", tmin) / r0 / s * ff("f12"); R37 = F1("EX-GC72", "f12_L37", tmin) / r0 / s * ff("f12"); sl = (R4 - R37) / 0.3
        a0 = F1("EX-GC68", "F_PN2_L426_0", tmin); A4 = F1("EX-GC68", "F_PN2_L4_2", tmin) / a0 / s * ff("fine"); A6 = F1("EX-GC68", "F_PN2_L426_2", tmin) / a0 / s * ff("fine"); sa = (A6 - A4) / 0.26
        P = [st[k]["Pi"] for k in ("f12", "fine")]; s8 = float(np.interp(st["f08"]["Pi"], P, [sl, sa]))
        B4 = F1("EX-GC72", "f08_L4", tmin) / F1("EX-GC72", "f08_0", tmin) / s * ff("f08")
        lam = [4 + (A4 - 1) / abs(sa), 4 + (B4 - 1) / abs(s8), 4 + (R4 - 1) / abs(sl)]; fit = np.polyfit([st[k]["Pi"] for k in ("fine", "f08", "f12")], lam, 1)
        o[norm] = dict(lam_f04_f08_f12=lam, intercept=float(fit[1]), slope_f12=sl)
    o["P2_R"] = F1("EX-GC72", "m045_L47", tmin) / F1("EX-GC71", "m045_0", tmin) / s; o["P3_R"] = F1("EX-GC72", "m10_L39", tmin) / F1("EX-GC71", "m10_0", tmin) / s
    o["P4_R"] = F1("EX-GC72", "m10_L4_dt05", tmin) / F1("EX-GC72", "m10_0_dt05", tmin) / s; out[f"tmin_{tmin}"] = o
out = json.loads(json.dumps(out, default=float)); (ROOT / "results/EX-GC72/recompute.json").write_text(json.dumps(out, indent=1)); print(json.dumps(out, indent=1))
