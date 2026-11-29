"""EX-GC73 scoring -> results/EX-GC73/summary.json: gate V and the registered verdict exactly as spec/EX-GC73_plan.md, plus
readings for all seven packets. Measured values are recomputed from the 68/71/72 run records (nominal normalisation; R_E with
the lattice v_E from EX-GC72 statics). EXPLORATORY. Our construction; not LaViolette's Model G and not Chain Theory."""
import json
from pathlib import Path
import numpy as np
ROOT = Path(__file__).resolve().parents[1]; OUT = ROOT / "results" / "EX-GC73"
J = lambda d, k: json.loads((ROOT / "results" / d / f"{d}_{k}.json").read_text()); F = lambda d, k: J(d, k)["F1"]; s = np.sqrt(0.96)
st = J("EX-GC72", "statics")
runs = {"base": (("EX-GC68", "PN2_L4_2"), ("EX-GC68", "PN2_L426_2"), 0.26, ("EX-GC68", "PN2_L4_0")),
        "m045": (("EX-GC71", "m045_L4"), ("EX-GC71", "m045_L426"), 0.26, ("EX-GC71", "m045_0")),
        "m08": (("EX-GC71", "m08_L4"), ("EX-GC71", "m08_L426"), 0.26, ("EX-GC71", "m08_0")),
        "m10": (("EX-GC71", "m10_L4"), ("EX-GC71", "m10_L426"), 0.26, ("EX-GC71", "m10_0")),
        "fine": (("EX-GC68", "F_PN2_L4_2"), ("EX-GC68", "F_PN2_L426_2"), 0.26, ("EX-GC68", "F_PN2_L426_0")),
        "f12": (("EX-GC72", "f12_L4"), ("EX-GC72", "f12_L37"), -0.3, ("EX-GC72", "f12_0")),
        "f08": (("EX-GC72", "f08_L4"), None, None, ("EX-GC72", "f08_0"))}
res = {"packets": {}}
for k, (a, b, dl, r) in runs.items():
    r0 = F(*r); R4 = F(*a) / r0 / s; fE = s / np.sqrt(1 - st[k]["vE"] ** 2); row = dict(Pi=st[k]["Pi"], meas_R4_nom=R4, meas_R4_E=R4 * fE)
    if b:
        Rb = F(*b) / r0 / s; sl = (Rb - R4) / dl; row.update(meas_slope=sl, meas_lam_nom=4 + (R4 - 1) / abs(sl), meas_lam_E=4 + (R4 * fE - 1) / abs(sl * fE))
    for mode in ("LAT", "CONT"):
        p = J("EX-GC73", f"{k}_{mode}"); A = p["R_nom"]["4.0"]; B = (p["R_nom"]["4.26"] - p["R_nom"]["4.0"]) / 0.26
        vE = st[k]["vE"] if mode == "LAT" else p["0.2"]["vE"]; fe = s / np.sqrt(1 - vE ** 2)        # LAT: lattice v_E (deviation D1)
        row[mode] = dict(R4_nom=A, slope=B, lam_nom=4 + (A - 1) / abs(B), R4_E=A * fe, lam_E=4 + (A * fe - 1) / abs(B * fe), vE=vE,
                         inst_R_nom=(p["0.2"]["F0_lapse"]) / (p["0.0"]["F0_lapse"]) / s)
    res["packets"][k] = row
f = res["packets"]["f12"]; L = J("EX-GC73", "f12_LAT")
V1 = abs(L["R_nom"]["4.0"] - 0.99329); V2 = abs(L["R_nom"]["3.7"] - 1.00592)
res["gate_V"] = dict(R4_LAT=L["R_nom"]["4.0"], R37_LAT=L["R_nom"]["3.7"], dev4=V1, dev37=V2, pass_=bool(V1 <= 0.0015 and V2 <= 0.0015))
Rc = f["CONT"]["R4_E"]; Rcn = f["CONT"]["R4_nom"]
def verdict(R, meas):
    if abs(R - meas) <= 0.002: return "physics"
    if abs(R - 1) <= 0.002 and abs(R - meas) >= 0.005: return "lattice"
    return "inconclusive"
res["verdict_rule_E"] = dict(R_CONT=Rc, meas=0.99225, rule=verdict(Rc, 0.99225)); res["verdict_rule_nom"] = dict(R_CONT=Rcn, meas=0.99329, rule=verdict(Rcn, 0.99329))
res["registered_verdict"] = res["verdict_rule_E"]["rule"] if res["gate_V"]["pass_"] else "inconclusive (gate V failed)"
res["CONT_minus_LAT_R4_nom"] = {k: v["CONT"]["R4_nom"] - v["LAT"]["R4_nom"] for k, v in res["packets"].items()}
res["meas_minus_LAT_R4_nom"] = {k: v["meas_R4_nom"] - v["LAT"]["R4_nom"] for k, v in res["packets"].items()}
P = [res["packets"][k] for k in ("fine", "f08", "f12")]
res["CONT_dust_intercept_fine_nom"] = float(np.polyfit([p["Pi"] for p in P], [p["CONT"]["lam_nom"] for p in P], 1)[1])
c = J("EX-GC73", "check"); res["C1"] = dict(rel=c["rel"], pass_=bool(abs(c["rel"]) <= 0.005))
res["core_h"] = sum(json.loads(p.read_text())["_meta"]["wall_s"] for p in OUT.glob("EX-GC73_*.json")) / 3600
(OUT / "summary.json").write_text(json.dumps(res, indent=1, default=float)); print(json.dumps({k: v for k, v in res.items() if k != "packets"}, indent=1, default=float))
for k, v in res["packets"].items():
    print(k, "Pi %.3f meas R4 %.5f lam %s | LAT R4 %.5f lam %.3f | CONT R4 %.5f lam %.3f lamE %.3f" % (v["Pi"], v["meas_R4_nom"], ("%.3f" % v["meas_lam_nom"]) if "meas_lam_nom" in v else "-", v["LAT"]["R4_nom"], v["LAT"]["lam_nom"], v["CONT"]["R4_nom"], v["CONT"]["lam_nom"], v["CONT"]["lam_E"]))
