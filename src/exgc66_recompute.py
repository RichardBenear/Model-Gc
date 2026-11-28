"""EX-GC66 recomputation -> results/EX-GC66/recompute.json: F1 by explicit design matrix (full window and t >= 2), then the
PN2 depth flatness, slopes, k* and lambda*(kappa -> 0) refitted. Shared: records, builders, evolve. EXPLORATORY. Our
construction; not LaViolette's Model G and not Chain Theory."""
import json
from pathlib import Path
import numpy as np
ROOT = Path(__file__).resolve().parents[1]; L = lambda d, k: json.loads((ROOT / "results" / d / f"{d}_{k}.json").read_text())
def F1(d, k, tmin):
    r = L(d, k)["runs"]; t = np.array(r["pair"]["t"]); y = np.array([a[0] - b[0] for a, b in zip(r["pair"]["Py"], r["one"]["Py"])]); m = t >= tmin - 1e-9
    return float(np.linalg.lstsq(np.stack([np.ones(m.sum()), t[m], t[m] ** 2], 1), y[m], rcond=None)[0][1])
rest = {0.25: ("EX-GC66", "P_q_0"), 0.5: ("EX-GC64", "P_shal_0"), 1.0: ("EX-GC64", "P_base_0"), 2.0: ("EX-GC64", "P_deep_0")}
Pn = {0.25: ("EX-GC66", "P_q_2"), 0.5: ("EX-GC64", "P_shal_2"), 1.0: ("EX-GC64", "P_base_2"), 2.0: ("EX-GC64", "P_deep_2")}; tag = {0.5: "shal", 1.0: "base", 2.0: "deep"}
out = {}
for tmin in (0.0, 2.0):
    R = lambda d, k, kap: F1(d, k, tmin) / F1(*rest[kap], tmin) / np.sqrt(0.96)
    RP = {k: R(*Pn[k], k) for k in Pn}; fit = np.polyfit(list(RP), list(RP.values()), 1); sl = (R("EX-GC66", "L45_shal_2", 0.5) - RP[0.5]) / 0.5
    pn2 = {k: R("EX-GC66", f"PN2_{tag[k]}_2", k) for k in (0.5, 1.0, 2.0)}
    sP = (RP[2.0] - RP[0.5]) / 1.5; sN2 = (pn2[2.0] - pn2[0.5]) / 1.5; sNm2 = (R("EX-GC66", "PNm2_deep_2", 2.0) - R("EX-GC66", "PNm2_shal_2", 0.5)) / 1.5
    kf = np.polyfit([-2, 0, 2], [sNm2, sP, sN2], 1)
    out[f"tmin_{tmin}"] = dict(R_P=RP, R0=float(fit[1]), dRdlam=sl, lam_star=4 + (fit[1] - 1) / abs(sl), PN2=pn2, PN2_spread=max(pn2.values()) - min(pn2.values()), slope_P=sP, slope_PN2=sN2, k_star=float(-kf[1] / kf[0]))
out = json.loads(json.dumps(out, default=float)); (ROOT / "results/EX-GC66/recompute.json").write_text(json.dumps(out, indent=1)); print(json.dumps(out, indent=1))
