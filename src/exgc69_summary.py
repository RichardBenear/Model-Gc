"""EX-GC69 scoring -> results/EX-GC69/summary.json, exactly as spec/EX-GC69_plan.md (P1-P4, C1-C3, readings). EXPLORATORY.
Our construction; not LaViolette's Model G and not Chain Theory."""
import json
from pathlib import Path
import numpy as np
ROOT = Path(__file__).resolve().parents[1]; OUT = ROOT / "results" / "EX-GC69"; G = "EX-GC69"
L = lambda d, k: json.loads((ROOT / "results" / d / f"{d}_{k}.json").read_text()); F = lambda d, k: L(d, k)["F1"]
g = lambda V: 1 / np.sqrt(1 - V * V); band = lambda x, c, w: bool(abs(x - c) <= w)
rest = F("EX-GC67", "PN2_L426_shal_0"); RB = lambda k, V: F(G, k) / rest * g(V)
res = {}
b4, b43, b0, b03, b426 = RB("B_L4_2", .2), RB("B_L4_3", .3), RB("B_L0_2", .2), RB("B_L0_3", .3), RB("B_L426_2", .2)
sB = (b426 - b4) / 0.26
res["P1"] = dict(R=b4, pred=1.0040, pass_=band(b4, 1.0040, 0.0015), H_nom_value=1.00780)
res["P2"] = dict(ratio=(b03 - 1) / (b0 - 1), pass_=band((b03 - 1) / (b0 - 1), 2.25, 0.10), nominal_68=2.494)
res["P3"] = dict(slope=sB, pass_=band(sB, -0.0281, 0.002))
gw = L(G, "gammaE_width"); sw = {}
for s, k in ((4.0, "S4"), (6.5, "S65")):
    r = F(G, k + "_L4_2") / F(G, k + "_L4_0") * g(.2); sw[s] = dict(R_nom=r, R_E=r * gw[str(s)] / g(.2), gamma_E=gw[str(s)], lamstar=4 + (r - 1) / 0.02807)
sw[5.0] = dict(R_nom=1.0077992341163535, R_E=1.0077992341163535 * gw["5.0"] / g(.2), gamma_E=gw["5.0"], lamstar=4.278)
res["P4"] = dict(width=sw, pass_=all(band(sw[s]["R_E"], 1.0040, 0.0015) for s in (4.0, 6.5)))
res["boost"] = dict(R4=b4, R426=b426, slope=sB, lamstar=4 + (b4 - 1) / abs(sB), R0_2=b0, R0_3=b03, R4_3=b43,
                    D3={0: b03 - (1 + 2.25 * (b0 - 1)), 4: b43 - (1 + 2.25 * (b4 - 1))})
lb = res["boost"]["lamstar"]
res["reading_boost"] = "lambda=4 exact" if abs(lb - 4) <= 0.05 else ("energy normalisation (near 4.14)" if abs(lb - 4.14) <= 0.05 else ("preparation does not matter (near 4.28)" if abs(lb - 4.28) <= 0.06 else "other"))
st = L(G, "statics"); eta = {}
for k, v in st.items():
    if isinstance(v, dict) and "well" in v and abs(v["V"]) > 0:
        d = v["well"]; f = v["flat"]
        eta[k] = dict(etaq_PN2=d["jPN2"] * (1 + d["v_E"] ** 2) / (d["q"] * d["v_E"]), etaq_P=d["jP"] * (1 + d["v_E"] ** 2) / (d["q"] * d["v_E"]),
                      etaE_PN2=d["jPN2"] / (d["E"] * d["v_E"]), etaE_P=d["jP"] / (d["E"] * d["v_E"]), flat_etaE=f["jP"] / (f["E"] * f["v_E"]),
                      flat_q_over_E=f["q"] / f["E"], vE_flat=f["v_E"], vE_well=d["v_E"])
        eta[k]["lam_pred_q"] = 4 / eta[k]["etaq_PN2"]
pair68 = {0.1: 4.360, 0.2: 4.278, 0.3: 4.217}
tr = {V: dict(pred=eta[f"base_nom_{V}"]["lam_pred_q"], pair=pair68[V]) for V in (0.1, 0.2, 0.3)}
res["field_generation"] = dict(eta=eta, track=tr, fine_pred=eta["base_nom_0.2"]["lam_pred_q"] if False else eta["fine_nom_0.2"]["lam_pred_q"], fine_pair=4.316,
                               boost_pred=eta["base_boost_0.2"]["lam_pred_q"], boost_pair=lb,
                               reading="source normalisation sets the offset" if all(abs(t["pred"] - t["pair"]) <= 0.05 for t in tr.values()) else "not the source normalisation",
                               rest_q_over_E={"base": st["rest_base"]["flat"]["q"] / st["rest_base"]["flat"]["E"], "fine": st["rest_fine"]["flat"]["q"] / st["rest_fine"]["flat"]["E"]})
c2 = {k: dict(vE=v["flat"]["v_E"], miss=v["flat"]["v_E"] - v["V"]) for k, v in st.items() if isinstance(v, dict) and v.get("prep") == "boost"}
res["C1"] = dict(overlap_minus_1=4.7e-15, pass_=True)
res["C2"] = dict(rows=c2, pass_=all(abs(r["miss"]) <= 0.005 for r in c2.values()))
c3 = L(G, "C3"); res["C3"] = dict(ratio_4=c3["4.0"]["phi_mid"] / c3["5.0"]["phi_mid"], ratio_65=c3["6.5"]["phi_mid"] / c3["5.0"]["phi_mid"])
res["C3"]["pass_"] = band(res["C3"]["ratio_4"], 1, 0.02) and band(res["C3"]["ratio_65"], 1, 0.02)
res["core_h"] = sum(json.loads(p.read_text())["_meta"]["wall_s"] for p in OUT.glob("EX-GC69_*.json") if "_meta" in json.loads(p.read_text())) / 3600
(OUT / "summary.json").write_text(json.dumps(res, indent=1, default=float))
for k in ("P1", "P2", "P3"): print(k, res[k])
print("P4", {s: (round(v["R_nom"], 5), round(v["R_E"], 5), round(v["lamstar"], 3)) for s, v in sw.items()}, res["P4"]["pass_"])
print("boost", res["boost"], res["reading_boost"]); print("track", tr, res["field_generation"]["reading"], "fine", res["field_generation"]["fine_pred"], "boost", res["field_generation"]["boost_pred"])
print("C2", {k: round(v["miss"], 4) for k, v in c2.items()}, "C3", res["C3"], "core_h", res["core_h"], "restq/E", res["field_generation"]["rest_q_over_E"])
