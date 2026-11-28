"""EX-GC65 recomputation -> results/EX-GC65/recompute.json: F1 by an explicit design matrix (full window and t >= 2), the
spin odd rates by lstsq on saved angle histories, and the frozen-coefficient prediction from the saved M with K60 written out.
Also (post hoc, not scored) the linear-in-kappa intercept of R(P) in the 49 box. Shared: records, builders, Hamiltonians.
EXPLORATORY. Our construction; not LaViolette's Model G and not Chain Theory."""
import json
from pathlib import Path
import numpy as np
ROOT = Path(__file__).resolve().parents[1]; OUT = ROOT / "results" / "EX-GC65"; L = lambda d, k: json.loads((ROOT / "results" / d / f"{d}_{k}.json").read_text())
def F1(d, k, tmin=0.0):
    r = L(d, k)["runs"]; t = np.array(r["pair"]["t"]); y = np.array([a[0] - b[0] for a, b in zip(r["pair"]["Py"], r["one"]["Py"])]); m = t >= tmin - 1e-9
    return float(np.linalg.lstsq(np.stack([np.ones(m.sum()), t[m], t[m] ** 2], 1), y[m], rcond=None)[0][1])
s = np.sqrt(0.96); res = {}
for tmin in (0.0, 2.0):
    row = {}
    for tag in ("shal", "deep"):
        row[tag] = dict(dR65=F1("EX-GC65", f"E_{tag}_2_65", tmin) / F1("EX-GC65", f"E_{tag}_0_65", tmin) / s - F1("EX-GC65", f"P_{tag}_2_65", tmin) / F1("EX-GC65", f"P_{tag}_0_65", tmin) / s,
                        R_P65=F1("EX-GC65", f"P_{tag}_2_65", tmin) / F1("EX-GC65", f"P_{tag}_0_65", tmin) / s)
    RP = [F1("EX-GC64", f"P_{t}_2", tmin) / F1("EX-GC64", f"P_{t}_0", tmin) / s for t in ("shal", "base", "deep")]
    row["R_P49_by_depth"] = RP; row["linear_fit_slope_intercept"] = np.polyfit([0.5, 1, 2], RP, 1).tolist(); res[f"tmin_{tmin}"] = row
K = dict(S=(-0.9975751952997015, 0.0927428947179676), J=(-0.9975414696755891, 0.0019794638314299963)); res["spin"] = {}
for f, key in (("A97", "axis_16"), ("A97", "plane_16"), ("A129", "plane_24")):
    v = L("EX-GC65", f)["sites"][key]; out = {}
    for r in ("PS", "H"):
        M = np.array(v[r]["M"]); om = (M[1, 0] - M[0, 1]) / 2; sh = (M[1, 0] + M[0, 1]) / 2; out[r] = {}
        for nm, off in (("S", 0), ("J", 6)):
            a = lambda rec: np.arctan2(np.array(rec)[:, off + 1], np.array(rec)[:, off]); odd = (a(v[r]["rec"]["up"]) - a(v[r]["rec"]["down"])) / 2; t = 0.1 * np.arange(len(odd))
            out[r][nm] = dict(meas=float(np.linalg.lstsq(np.stack([np.ones_like(t), t], 1), odd, rcond=None)[0][1]), pred=K[nm][0] * om + K[nm][1] * sh)
    res["spin"][key] = {nm: dict(meas=out["H"][nm]["meas"] / out["PS"][nm]["meas"], pred=out["H"][nm]["pred"] / out["PS"][nm]["pred"]) for nm in ("S", "J")}
(OUT / "recompute.json").write_text(json.dumps(res, indent=1)); print(json.dumps(res, indent=1))
