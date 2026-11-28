"""EX-GC65 scoring -> results/EX-GC65/summary.json, gates exactly as spec/EX-GC65_plan.md (P1-P5, C1-C3) plus the reported
depth-slope reading. EXPLORATORY. Our construction; not LaViolette's Model G and not Chain Theory."""
import json, hashlib
from pathlib import Path
import numpy as np
ROOT = Path(__file__).resolve().parents[1]; OUT = ROOT / "results" / "EX-GC65"
L = lambda d, k: json.loads((ROOT / "results" / d / f"{d}_{k}.json").read_text()); F = lambda d, k: L(d, k)["F1"]; s = np.sqrt(0.96)
A97, A129 = L("EX-GC65", "A97")["sites"], L("EX-GC65", "A129")["sites"]; sites = dict(axis_16=A97["axis_16"], plane_16=A97["plane_16"], plane_24=A129["plane_24"]); res = {}
res["P1"] = {k: dict(meas=v["ratio_meas"]["S"], pred=v["ratio_pred"]["S"], diff=v["ratio_meas"]["S"] - v["ratio_pred"]["S"]) for k, v in sites.items()}
res["P1"]["pass_"] = bool(all(abs(v["diff"]) <= 0.002 for k, v in res["P1"].items() if k != "pass_"))
res["P2"] = {k: dict(J=sites[k]["ratio_meas"]["J"], J_pred=sites[k]["ratio_pred"]["J"], diff_from_dipole=sites[k]["ratio_meas"]["J"] - 0.9930) for k in ("plane_16", "plane_24")}
res["P2"]["pass_"] = bool(all(abs(res["P2"][k]["diff_from_dipole"]) <= 0.003 for k in ("plane_16", "plane_24")))
res["P3"] = dict(dev16=sites["plane_16"]["ratio_meas"]["S"] - 0.9930, dev24=sites["plane_24"]["ratio_meas"]["S"] - 0.9930,
                 pass_=bool(abs(sites["plane_24"]["ratio_meas"]["S"] - 0.9930) < abs(sites["plane_16"]["ratio_meas"]["S"] - 0.9930)))
rows = {}
for tag in ("shal", "deep"):
    p49 = F("EX-GC64", f"P_{tag}_2") / F("EX-GC64", f"P_{tag}_0") / s; e49 = F("EX-GC64", f"E_{tag}_2") / F("EX-GC64", f"P_{tag}_0") / s
    e49o = F("EX-GC64", f"E_{tag}_2") / F("EX-GC65", f"E_{tag}_0_49") / s
    p65 = F("EX-GC65", f"P_{tag}_2_65") / F("EX-GC65", f"P_{tag}_0_65") / s; e65 = F("EX-GC65", f"E_{tag}_2_65") / F("EX-GC65", f"E_{tag}_0_65") / s
    rows[tag] = dict(R_P49=p49, R_E49_shared=e49, R_E49_own=e49o, dR49=e49 - p49, R_P65=p65, R_E65_own=e65, dR65=e65 - p65)
res["P4"] = dict(rows, pass_=bool(all(abs(v["dR65"] - v["dR49"]) <= 0.002 for v in rows.values())))
res["P5"] = dict(diff={k: v["R_E49_own"] - v["R_E49_shared"] for k, v in rows.items()}, pass_=bool(all(abs(v["R_E49_own"] - v["R_E49_shared"]) <= 0.001 for v in rows.values())))
D49 = rows["deep"]["R_P49"] - rows["shal"]["R_P49"]; D65 = rows["deep"]["R_P65"] - rows["shal"]["R_P65"]; ch = D65 / D49 - 1
res["depth_slope"] = dict(D49=D49, D65=D65, rel_change=ch, reading="depth" if abs(ch) < 0.2 else ("box" if abs(D65) < 0.5 * abs(D49) else "mixed"))
res["C1"] = dict(rel=sites["axis_16"]["PS"]["meas"]["S"] / L("EX-GC64", "spin")["runs"]["axis_16"]["PS"]["Omega"] - 1)
res["C1"]["pass_"] = bool(abs(res["C1"]["rel"]) < 1e-10)
res["C2"] = dict(max_even_over_odd=max(v[r]["even"][k] / abs(v[r]["meas"][k]) for v in sites.values() for r in ("PS", "H") for k in ("S", "J")))
res["C2"]["pass_"] = bool(res["C2"]["max_even_over_odd"] < 1e-6)
H = L("EX-GC65", "hash"); H.pop("_meta"); now = {p.name: hashlib.sha256(p.read_bytes()).hexdigest() for p in sorted((ROOT / "results/EX-GC64").glob("EX-GC64_[PE]_*.json"))}
res["C3"] = dict(pass_=bool(H == now), n=len(now))
res["core_h"] = sum(json.loads(p.read_text())["_meta"]["wall_s"] for p in OUT.glob("EX-GC65_*.json")) / 3600
(OUT / "summary.json").write_text(json.dumps(res, indent=1)); print(json.dumps(res, indent=1))
