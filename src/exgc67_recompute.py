"""EX-GC67 recomputation -> results/EX-GC67/recompute.json: F1 by an explicit lstsq design matrix [1, t, t^2] on the saved
pair-minus-single histories, full window and t >= 2 (t >= 3 on the refined lattice, the same physical time), for every R and
Delta. Shared: records, builders, evolve. EXPLORATORY. Our construction; not LaViolette's Model G and not Chain Theory."""
import json
from pathlib import Path
import numpy as np
ROOT = Path(__file__).resolve().parents[1]; L = lambda d, k: json.loads((ROOT / "results" / d / f"{d}_{k}.json").read_text())
def F1(d, k, tmin):
    rec = L(d, k); r = rec["runs"]; sc = 1.5 if rec.get("grid") == "fine" else 1.0
    t = np.array(r["pair"]["t"]); y = np.array([a[0] - b[0] for a, b in zip(r["pair"]["Py"], r["one"]["Py"])]); m = t >= tmin * sc - 1e-9
    return float(np.linalg.lstsq(np.stack([np.ones(m.sum()), t[m], t[m] ** 2], 1), y[m], rcond=None)[0][1])
G = "EX-GC67"; out = {}
for tmin in (0.0, 2.0):
    R = lambda k, rest, V=0.2, rd=G: F1(G, k, tmin) / F1(rd, rest, tmin) / np.sqrt(1 - V * V)
    b4 = R("P_L4_shal_2", "P_shal_0", rd="EX-GC64"); b0 = R("L0_shal_2", "P_shal_0", rd="EX-GC64")
    f4 = R("F_P_L4_shal_2", "F_P_L4_shal_0"); f0 = R("F_L0_shal_2", "F_P_L4_shal_0")
    out[f"tmin_{tmin}"] = dict(P1=R("PN2_L426_k3_2", "PN2_L426_k3_0"), P2=R("P_L4_k3_2", "P_L4_k3_0"), P3=R("P_L426_k3_2", "P_L426_k3_0"),
        P4_P=R("P_L4_shal_3", "P_shal_0", 0.3, "EX-GC64"), P4_PN2=R("PN2_L426_shal_3", "PN2_L426_shal_0", 0.3),
        base_L4=b4, fine_L4=f4, base_L0=b0, fine_L0=f0, D_L4=f4 - b4, D_L0=f0 - b0, offset_ratio=(f4 - 1 + 0.00447) / (b4 - 1 + 0.00447))
(ROOT / "results/EX-GC67/recompute.json").write_text(json.dumps(out, indent=1)); print(json.dumps(out, indent=1))
