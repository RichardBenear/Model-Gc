"""EX-GC70 scoring -> results/EX-GC70/summary.json, gates exactly as spec/EX-GC70_plan.md. EXPLORATORY. Our construction;
not LaViolette's Model G and not Chain Theory."""
import json
from pathlib import Path
import numpy as np
ROOT = Path(__file__).resolve().parents[1]; OUT = ROOT / "results" / "EX-GC70"
L = lambda d, k: json.loads((ROOT / "results" / d / f"{d}_{k}.json").read_text()); F = lambda d, k: L(d, k)["F1"]; s = np.sqrt(0.96)
rest = {0.5: ("EX-GC64", "P_shal_0"), 1.0: ("EX-GC64", "P_base_0"), 2.0: ("EX-GC64", "P_deep_0")}
R = lambda k, kap: F("EX-GC70", k) / F(*rest[kap]) / s
res = {}
E = {r: L("EX-GC70", f"E_{r}") for r in ("P", "RL", "PN2", "RPN2")}; dr = {r: E[r]["drift_rel"] for r in E}
res["70A_drift_rel"] = dr
res["P1"] = dict(P=dr["P"], RL=dr["RL"], pass_=bool(dr["P"] < 1e-4 and dr["RL"] < 1e-4))
res["P2"] = dict(ratio=dr["PN2"] / dr["RL"], pass_=bool(dr["PN2"] > 10 * dr["RL"]))
res["RPN2_reading"] = dict(drift_rel=dr["RPN2"], conserves=bool(dr["RPN2"] < 1e-4))
Rq = {0.5: R("RLq_shal_2", 0.5), 1.0: R("RLq_base_2", 1.0), 2.0: R("RLq_deep_2", 2.0)}; res["R_RLq"] = {str(k): v for k, v in Rq.items()}
sl = (Rq[2.0] - Rq[0.5]) / 1.5; res["P3"] = dict(slope_per_kappa0=sl, pass_=bool(abs(sl) < 0.002))
lsl = (R("RLq_shal_2_L426", 0.5) - Rq[0.5]) / 0.26; lam = 4 + (Rq[0.5] - 1) / abs(lsl); pred = L("EX-GC70", "statics")["RL"]["lam_pred"]
res["P4"] = dict(lam_star=lam, dRdlam=lsl, pred=pred, pass_=bool(abs(lam - pred) <= 0.06))
res["reading_lambda4"] = "within 4.00 +- 0.06" if abs(lam - 4) <= 0.06 else ("near 4.26" if abs(lam - 4.26) <= 0.06 else "neither")
RL = {0.5: R("RL_shal_2", 0.5), 2.0: R("RL_deep_2", 2.0)}; res["R_RL"] = {str(k): v for k, v in RL.items()}
res["lapse_backreaction"] = {str(k): Rq[k] - RL[k] for k in RL}; res["slope_RL"] = (RL[2.0] - RL[0.5]) / 1.5
c3 = F("EX-GC70", "RLq_shal_0") / F("EX-GC64", "P_shal_0") - 1; res["C3"] = dict(rel=c3, pass_=bool(abs(c3) < 1e-3))
C = L("EX-GC70", "checks"); res["C1"] = dict(herm=C["C1_herm"], expect=C["C1_expect"], pass_=bool(max(C["C1_herm"], C["C1_expect"]) < 1e-12))
res["C2"] = dict(v=C["C2_dHdN_fd_max"], pass_=bool(C["C2_dHdN_fd_max"] < 1e-6))
res["core_h"] = sum(json.loads(p.read_text())["_meta"]["wall_s"] for p in OUT.glob("EX-GC70_*.json") if "_meta" in json.loads(p.read_text())) / 3600
(OUT / "summary.json").write_text(json.dumps(res, indent=1, default=float)); print(json.dumps(res, indent=1, default=float))
