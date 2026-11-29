"""EX-GC74 scoring -> results/EX-GC74/summary.json, gates exactly as spec/EX-GC74_plan.md, plus the post hoc box-size reading.
EXPLORATORY. Our construction; not LaViolette's Model G and not Chain Theory."""
import json
from pathlib import Path
import numpy as np
ROOT = Path(__file__).resolve().parents[1]; OUT = ROOT / "results" / "EX-GC74"
J = lambda d, k: json.loads((ROOT / "results" / d / f"{d}_{k}.json").read_text()); s = np.sqrt(0.96)
t0 = J("EX-GC74", "t0"); L = J("EX-GC73", "m10_LAT"); res = {"t0": {}}
lat = {V: L[V]["F1_lapse"] + 4 * L[V]["F1_shift_per_lam"] for V in ("0.0", "0.2")}       # LAT F1 at kappa0/2
for k, v in t0.items():
    if k in ("_meta", "C1"): continue
    res["t0"][k] = dict(lin_over_formula=v["lin"] / v["formula_LAT"], run_over_lin=v["run"] / v["lin"])
res["P1"] = dict(vals={k: res["t0"][f"m10_{V}_0.5"]["lin_over_formula"] for k, V in (("V0", "0.0"), ("V2", "0.2"))}); res["P1"]["pass_"] = bool(all(abs(x - 1) <= 0.01 for x in res["P1"]["vals"].values()))
d = {ks: {V: res["t0"][f"m10_{V}_{ks}"]["run_over_lin"] - 1 for V in ("0.0", "0.2")} for ks in ("0.5", "0.25", "0.125")}
res["P2"] = dict(departures=d, ratio={V: d["0.25"][V] / d["0.5"][V] for V in ("0.0", "0.2")}); res["P2"]["pass_"] = bool(all(abs(x - 0.5) <= 0.125 for x in res["P2"]["ratio"].values()))
meas = {0.5: (J("EX-GC71", "m10_0")["F1"], J("EX-GC71", "m10_L4")["F1"]), 0.25: (J("EX-GC74", "m10_0_k4")["F1"], J("EX-GC74", "m10_L4_k4")["F1"]), 0.125: (J("EX-GC74", "m10_0_k8")["F1"], J("EX-GC74", "m10_L4_k8")["F1"])}
RL = lat["0.2"] / lat["0.0"] / s; rows = {}
for ks, (r0, r2) in meas.items():
    sc = ks / 0.5; rows[str(ks)] = dict(D_rest=r0 / (lat["0.0"] * sc) - 1, D_mov=r2 / (lat["0.2"] * sc) - 1, R_meas=r2 / r0 / s, R_LAT=RL, resid=r2 / r0 / s - RL,
                                        t0_share_rest=t0[f"m10_0.0_{ks}"]["run"] / r0, t0_share_mov=t0[f"m10_0.2_{ks}"]["run"] / r2)
res["rows"] = rows
res["P3"] = dict(D=rows["0.25"]["D_rest"], pred=-0.0418, pass_=bool(abs(rows["0.25"]["D_rest"] + 0.0418) <= 0.010))
res["P4"] = dict(resid=rows["0.25"]["resid"], pred=0.00103, pass_=bool(abs(rows["0.25"]["resid"] - 0.00103) <= 0.0005))
res["C1"] = t0["C1"]; res["C1"]["pass_"] = bool(t0["C1"]["rel"] < 1e-6)
c2 = abs(J("EX-GC74", "m10_0_k4")["kappa"] / J("EX-GC71", "m10_0")["kappa"] * 2 - 1); res["C2"] = dict(rel=c2, pass_=bool(c2 < 1e-12))
# post hoc box-size reading (kappa0/8, exact t = 0 force in linear fields; formula is free space)
b = J("EX-GC74", "box_posthoc"); fo = {V: t0[f"m10_{V}_0.125"]["formula_LAT"] for V in ("0.0", "0.2")}; bx = {}
for n in (49, 73, 97):
    r0, r2 = b[f"n{n}_0.0"]["lin"], b[f"n{n}_0.2"]["lin"]; bx[n] = dict(rest_over_formula=r0 / fo["0.0"], mov_over_formula=r2 / fo["0.2"], R=r2 / r0 / s)
x = {n: 1 / n ** 2 for n in bx}; ext = lambda key: float(np.polyfit([x[73], x[97]], [bx[73][key], bx[97][key]], 1)[1])
res["box_posthoc"] = dict(rows=bx, R_formula=fo["0.2"] / fo["0.0"] / s, extrap_1_over_n2=dict(rest=ext("rest_over_formula"), mov=ext("mov_over_formula"), R=ext("R")))
res["core_h"] = sum(json.loads(p.read_text())["_meta"]["wall_s"] for p in OUT.glob("EX-GC74_*.json")) / 3600
(OUT / "summary.json").write_text(json.dumps(res, indent=1, default=float)); print(json.dumps(res, indent=1, default=float))
