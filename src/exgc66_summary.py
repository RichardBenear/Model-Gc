"""EX-GC66 scoring -> results/EX-GC66/summary.json, gates exactly as spec/EX-GC66_plan.md, plus registered readings
(lambda*(kappa -> 0); PN2 depth flatness; zero-slope exponent k*). EXPLORATORY. Our construction; not LaViolette's Model G and
not Chain Theory."""
import json
from pathlib import Path
import numpy as np
ROOT = Path(__file__).resolve().parents[1]; OUT = ROOT / "results" / "EX-GC66"
L = lambda d, k: json.loads((ROOT / "results" / d / f"{d}_{k}.json").read_text()); F = lambda d, k: L(d, k)["F1"]; s = np.sqrt(0.96); K = 0.02943
rest = {0.25: ("EX-GC66", "P_q_0"), 0.5: ("EX-GC64", "P_shal_0"), 1.0: ("EX-GC64", "P_base_0"), 2.0: ("EX-GC64", "P_deep_0")}
R = lambda d, k, kap: F(d, k) / F(*rest[kap]) / s
RP = {0.25: R("EX-GC66", "P_q_2", 0.25), 0.5: R("EX-GC64", "P_shal_2", 0.5), 1.0: R("EX-GC64", "P_base_2", 1.0), 2.0: R("EX-GC64", "P_deep_2", 2.0)}
C = L("EX-GC66", "checks"); st = C["strength"]; res = {"R_P": {str(k): v for k, v in RP.items()}}
fit65 = np.polyfit([0.5, 1, 2], [RP[0.5], RP[1.0], RP[2.0]], 1); pred_q = float(np.polyval(fit65, 0.25))
res["P1"] = dict(R=RP[0.25], pred=pred_q, pass_=bool(abs(RP[0.25] - 1.0054) <= 0.001))
sl = {"shal": (R("EX-GC66", "L45_shal_2", 0.5) - RP[0.5]) / 0.5, "deep": (R("EX-GC66", "L45_deep_2", 2.0) - RP[2.0]) / 0.5}
res["P2"] = dict(slope=sl, pass_=bool(all(abs(v + 0.0294) <= 0.003 for v in sl.values()) and abs(sl["shal"] - sl["deep"]) <= 0.002))
fit = np.polyfit(list(RP), list(RP.values()), 1); R0 = float(fit[1]); sm = sl["shal"]
res["lambda_star"] = dict(R0=R0, dRdkappa=float(fit[0]), dRdlam_shal=sm, lam_star_kappa0=4 + (R0 - 1) / abs(sm),
                          lam_star_at_base=4 + (RP[1.0] - 1) / abs(sm), reading="4 exact (within 0.05)" if abs((R0 - 1) / abs(sm)) <= 0.05 else "not 4")
rows = {}; jobs = {"PN2": (0.5, 1.0, 2.0), "PNm2": (0.5, 2.0), "RPN2": (0.5, 2.0)}; tag = {0.5: "shal", 1.0: "base", 2.0: "deep"}
for r, ks in jobs.items():
    for kap in ks:
        Rr = R("EX-GC66", f"{r}_{tag[kap]}_2", kap); le = st[f"{r}_{kap}"]["lam_eff"]; pr = -K * (le - 4)
        rows[f"{r}_{tag[kap]}"] = dict(R=Rr, dR=Rr - RP[kap], pred=pr, lam_eff=le, pass_=bool(abs(Rr - RP[kap] - pr) <= 0.0015))
res["P3"] = dict(rows, pass_=bool(all(v["pass_"] for v in rows.values())))
slope = lambda r: (rows[f"{r}_deep"]["R"] - rows[f"{r}_shal"]["R"]) / 1.5
sP = (RP[2.0] - RP[0.5]) / 1.5; sN2, sNm2, sR = slope("PN2"), slope("PNm2"), slope("RPN2")
res["P4"] = dict(slope_P=sP, slope_PN2=sN2, pass_=bool(abs(sN2) < abs(sP)))
v3 = [rows["PN2_shal"]["R"], rows["PN2_base"]["R"], rows["PN2_deep"]["R"]]
kk = np.array([-2, 0, 2.0]); ss = np.array([sNm2, sP, sN2]); kfit = np.polyfit(kk, ss, 1)
res["mechanism"] = dict(PN2_R=v3, PN2_flat_pm=float(max(abs(np.array(v3) - np.mean(v3)))), PN2_flat=bool(max(abs(np.array(v3) - np.mean(v3))) <= 0.002),
                        slopes=dict(PNm2=sNm2, P=sP, PN2=sN2, RPN2=sR), k_star=float(-kfit[1] / kfit[0]), PN2_mean_R=float(np.mean(v3)))
res["C1"] = dict(rel=F("EX-GC66", "PN2_base_0") / F("EX-GC64", "P_base_0") - 1); res["C1"]["pass_"] = bool(abs(res["C1"]["rel"]) < 1e-3)
res["C2"] = dict(v=max(C["C2"], C["C2_src"]), pass_=bool(max(C["C2"], C["C2_src"]) == 0)); res["C3"] = dict(herm=C["C3_herm"], expect=C["C3_expect"], pass_=bool(C["C3_herm"] < 1e-14 and C["C3_expect"] < 1e-14))
res["core_h"] = sum(json.loads(p.read_text())["_meta"]["wall_s"] for p in OUT.glob("EX-GC66_*.json")) / 3600
(OUT / "summary.json").write_text(json.dumps(res, indent=1)); print(json.dumps(res, indent=1))
