"""EX-GC72 scoring -> results/EX-GC72/summary.json, gates exactly as spec/EX-GC72_plan.md. EXPLORATORY. Our construction;
not LaViolette's Model G and not Chain Theory."""
import json
from pathlib import Path
import numpy as np
ROOT = Path(__file__).resolve().parents[1]; OUT = ROOT / "results" / "EX-GC72"
J = lambda d, k: json.loads((ROOT / "results" / d / f"{d}_{k}.json").read_text()); F = lambda d, k: J(d, k)["F1"]
st = J("EX-GC72", "statics"); s = np.sqrt(0.96)
fE = lambda g: s / np.sqrt(1 - st[g]["vE"] ** 2)          # nominal -> measured-velocity normalisation
res = {}
# 72A fine m = 1.2
r0 = F("EX-GC72", "f12_0"); R4n = F("EX-GC72", "f12_L4") / r0 / s; R37n = F("EX-GC72", "f12_L37") / r0 / s
out = {}
for norm, ff in (("E", fE("f12")), ("nom", 1.0)):
    R4, R37 = R4n * ff, R37n * ff; sl = (R4 - R37) / 0.3; out[norm] = dict(R4=R4, R37=R37, slope=sl, lam_star=4 + (R4 - 1) / abs(sl))
res["f12"] = out; res["P1"] = dict(lam_star_E=out["E"]["lam_star"], pred=3.81, pass_=bool(abs(out["E"]["lam_star"] - 3.81) <= 0.06),
                                   H4_region=bool(out["E"]["lam_star"] >= 3.95))
# fine m = 0.4 anchor (68) and m = 0.8 reading (slope interpolated in Pi between fine 0.4 and 1.2)
a0 = F("EX-GC68", "F_PN2_L426_0"); f04 = {}
for norm, ff in (("E", fE("fine")), ("nom", 1.0)):
    R4 = F("EX-GC68", "F_PN2_L4_2") / a0 / s * ff; R6 = F("EX-GC68", "F_PN2_L426_2") / a0 / s * ff; sl = (R6 - R4) / 0.26; f04[norm] = dict(R4=R4, slope=sl, lam_star=4 + (R4 - 1) / abs(sl))
res["f04"] = f04; Pi = {k: st[k]["Pi"] for k in ("fine", "f08", "f12")}
f08 = {}
for norm, ff in (("E", fE("f08")), ("nom", 1.0)):
    R4 = F("EX-GC72", "f08_L4") / F("EX-GC72", "f08_0") / s * ff
    sl = np.interp(Pi["f08"], [Pi["f12"], Pi["fine"]], [out[norm]["slope"], f04[norm]["slope"]]); f08[norm] = dict(R4=R4, slope=float(sl), lam_star=4 + (R4 - 1) / abs(sl))
res["f08"] = f08; res["f08_reading"] = dict(lam_star_E=f08["E"]["lam_star"], H_lin=3.878)
x = [Pi["fine"], Pi["f08"], Pi["f12"]]
for norm in ("E", "nom"):
    y = [f04[norm]["lam_star"], f08[norm]["lam_star"], out[norm]["lam_star"]]; fit = np.polyfit(x, y, 1)
    res[f"fine_line_{norm}"] = dict(Pi=x, lam=y, slope=float(fit[0]), intercept=float(fit[1]))
# 72B brackets (nominal), 71 rests
R47 = F("EX-GC72", "m045_L47") / F("EX-GC71", "m045_0") / s; R39 = F("EX-GC72", "m10_L39") / F("EX-GC71", "m10_0") / s
res["P2"] = dict(R=R47, pred=0.99880, pass_=bool(abs(R47 - 0.99880) <= 0.001))
res["P3"] = dict(R=R39, pred=1.00166, pass_=bool(abs(R39 - 1.00166) <= 0.001))
# bracketed crossings: linear interpolation between the bracketing points (nominal)
R71 = lambda k: F("EX-GC71", k) / F("EX-GC71", k.split("_")[0] + "_0") / s
m45 = [(4.0, R71("m045_L4")), (4.26, R71("m045_L426")), (4.7, R47)]; m10 = [(3.9, R39), (4.0, R71("m10_L4")), (4.26, R71("m10_L426"))]
cross = lambda pts: float(np.interp(1.0, [p[1] for p in pts][::-1], [p[0] for p in pts][::-1]))
res["bracketed_crossing_nom"] = dict(m045=cross(m45), m10=float(np.interp(1.0, [m10[1][1], m10[0][1]], [4.0, 3.9])))
# 72C half time step
Rdt = F("EX-GC72", "m10_L4_dt05") / F("EX-GC72", "m10_0_dt05") / s; res["P4"] = dict(R=Rdt, pred=0.99800, below_1=bool(Rdt < 1), pass_=bool(abs(Rdt - 0.998) <= 0.001))
# checks
ph = {k: st[k]["phi_mid"] for k in ("fine", "f08", "f12")}; res["C1"] = dict(phi_mid=ph, rel={k: ph[k] / ph["fine"] - 1 for k in ph}, pass_=bool(all(abs(ph[k] / ph["fine"] - 1) <= 0.02 for k in ph)))
res["C2"] = {k: dict(vE=st[k]["vE"], Pi=st[k]["Pi"], lam_GR=st[k]["lam_GR"]) for k in st if k != "_meta"}
res["C3"] = dict(kappa_m045=abs(J("EX-GC72", "m045_L47")["kappa"] / J("EX-GC71", "m045_L4")["kappa"] - 1), kappa_m10=abs(J("EX-GC72", "m10_L39")["kappa"] / J("EX-GC71", "m10_L4")["kappa"] - 1))
res["C3"]["pass_"] = bool(max(res["C3"].values()) < 1e-12)
res["core_h"] = sum(json.loads(p.read_text())["_meta"]["wall_s"] for p in OUT.glob("EX-GC72_*.json")) / 3600
(OUT / "summary.json").write_text(json.dumps(res, indent=1, default=float)); print(json.dumps(res, indent=1, default=float))
