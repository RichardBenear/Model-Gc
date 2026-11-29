"""EX-GC74 recomputation -> results/EX-GC74/recompute.json: F1 by explicit design matrix (full window and t >= 2), then R and
the residual against LAT at each kappa. Shared: records, LAT components. EXPLORATORY. Our construction; not LaViolette's
Model G and not Chain Theory."""
import json
from pathlib import Path
import numpy as np
ROOT = Path(__file__).resolve().parents[1]; J = lambda d, k: json.loads((ROOT / "results" / d / f"{d}_{k}.json").read_text())
def F1(d, k, tmin):
    r = J(d, k)["runs"]; t = np.array(r["pair"]["t"]); y = np.array([a[0] - b[0] for a, b in zip(r["pair"]["Py"], r["one"]["Py"])]); m = t >= tmin - 1e-9
    return float(np.linalg.lstsq(np.stack([np.ones(m.sum()), t[m], t[m] ** 2], 1), y[m], rcond=None)[0][1])
L = J("EX-GC73", "m10_LAT"); RL = (L["0.2"]["F1_lapse"] + 4 * L["0.2"]["F1_shift_per_lam"]) / (L["0.0"]["F1_lapse"] + 4 * L["0.0"]["F1_shift_per_lam"]) / np.sqrt(0.96)
runs = {"0.5": (("EX-GC71", "m10_0"), ("EX-GC71", "m10_L4")), "0.25": (("EX-GC74", "m10_0_k4"), ("EX-GC74", "m10_L4_k4")), "0.125": (("EX-GC74", "m10_0_k8"), ("EX-GC74", "m10_L4_k8"))}
out = {f"tmin_{tm}": {ks: dict(R=F1(*b, tm) / F1(*a, tm) / np.sqrt(0.96), resid=F1(*b, tm) / F1(*a, tm) / np.sqrt(0.96) - RL) for ks, (a, b) in runs.items()} for tm in (0.0, 2.0)}
(ROOT / "results/EX-GC74/recompute.json").write_text(json.dumps(out, indent=1)); print(json.dumps(out, indent=1))
