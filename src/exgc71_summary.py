"""EX-GC71 scoring -> results/EX-GC71/summary.json, gates exactly as spec/EX-GC71_plan.md, plus checks C1-C3. EXPLORATORY.
Our construction; not LaViolette's Model G and not Chain Theory."""
import json, sys
from pathlib import Path
import numpy as np
sys.path.insert(0, str(Path(__file__).resolve().parent))
import exgc71 as E, exgc51 as G, exgc52 as S, exgc67 as E67
ROOT = Path(__file__).resolve().parents[1]; OUT = ROOT / "results" / "EX-GC71"
L = lambda k: json.loads((OUT / f"EX-GC71_{k}.json").read_text()); s = np.sqrt(0.96); st = L("statics"); DELTA = 0.231; SL5 = -0.0281
pred = {"m045": 4.573, "m08": 4.073, "m10": 3.970}; res = {"rows": {}}
for i, k in enumerate(("m045", "m08", "m10")):
    F0 = L(f"{k}_0")["F1"]; R4 = L(f"{k}_L4")["F1"] / F0 / s; R426 = L(f"{k}_L426")["F1"] / F0 / s; sl = (R426 - R4) / 0.26
    lam = 4 + (R4 - 1) / abs(sl); lamGR = st[k]["lam_GR"]
    res["rows"][k] = dict(R4=R4, R426=R426, slope=sl, lam_star=lam, lam_star_sl5=4 + (R4 - 1) / abs(SL5), lam_GR=lamGR, delta=lamGR - lam,
                          R4_minus_RGR4=R4 - (1 + abs(sl) * (lamGR - 4)), pred=pred[k], pass_=bool(abs(lam - pred[k]) <= 0.06))
    res[f"P{i + 1}"] = res["rows"][k]["pass_"]
res["P4"] = dict(slopes={k: v["slope"] for k, v in res["rows"].items()}, pass_=bool(all(abs(v["slope"] / SL5 - 1) <= 0.15 for v in res["rows"].values())))
d = [v["delta"] for v in res["rows"].values()]; res["delta_spread"] = max(d) - min(d); res["delta_const"] = bool(max(d) - min(d) < 0.08); res["delta_mean"] = float(np.mean(d))
res["H_size_check"] = {k: abs(v["lam_star"] - 4.28) for k, v in res["rows"].items()}
# C1 midpoint depth per mass vs m = 0.6
c1 = {}
for k in ("base", "m045", "m08", "m10"):
    g = E67.GRID[k]; p1, p2, kap, m, c = E67.setup(0.0, 0.5, g); f, gg, info = S.initial_field([p1, p2], [m, m], 0.0, kap, g["n"], c, 0.0); c1[k] = float(1 - G.Nf(f)[c, c, c])
res["C1"] = dict(phi_mid=c1, rel={k: c1[k] / c1["base"] - 1 for k in c1}, pass_=bool(all(abs(c1[k] / c1["base"] - 1) <= 0.02 for k in c1)))
# C2 lattice centre-of-energy velocity, flat N
c2 = {}
for k in ("base", "m045", "m08", "m10"):
    g = E67.GRID[k]; n = g["n"]; m = g["m"]; p1, p2, kap, m, c = E67.setup(0.2, 0.5, g); N = np.ones((n, n, n)); H = lambda p: G.Hm(p, N, m, 0.0)
    def rk(p, dt):
        k1 = -1j * H(p); k2 = -1j * H(p + dt / 2 * k1); k3 = -1j * H(p + dt / 2 * k2); k4 = -1j * H(p + dt * k3); return p + dt / 6 * (k1 + 2 * k2 + 2 * k3 + k4)
    En = float(np.real(np.vdot(p1, H(p1)))); xe = lambda p: float(np.sum(np.arange(n)[:, None, None] * np.real(np.sum(p.conj() * H(p), -1))))
    c2[k] = dict(vE_lattice=(xe(rk(p1, 1e-3)) - xe(rk(p1, -1e-3))) / 2e-3 / En, v_GR_packet=st[k if k != "base" else "s5"]["v"])
res["C2"] = c2
c3 = {k: abs(E.lam_GR(m, 5.0, 0.2, 161)["lam_GR"] - st[k]["lam_GR"]) for k, m in (("s5", 0.6), ("m045", 0.45), ("m08", 0.8), ("m10", 1.0))}
res["C3"] = dict(diff=c3, pass_=bool(max(c3.values()) <= 0.005))
res["core_h"] = sum(L(p.stem[8:])["_meta"]["wall_s"] for p in OUT.glob("EX-GC71_*.json") if p.stem[8:] not in ("statics",)) / 3600
(OUT / "summary.json").write_text(json.dumps(res, indent=1, default=float)); print(json.dumps(res, indent=1, default=float))
