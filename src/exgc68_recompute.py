"""EX-GC68 recomputation -> results/EX-GC68/recompute.json: F1 by an explicit lstsq design matrix [1, t, t^2] on the saved
pair-minus-single histories, full window and t >= 2 (t >= 3 on the fine lattice), both normalisations; slopes, lambda*(V),
fine-grid lambda*, same-window V^2 departures. Shared: records, builders, evolve. EXPLORATORY. Our construction; not
LaViolette's Model G and not Chain Theory."""
import json
from pathlib import Path
import numpy as np
ROOT = Path(__file__).resolve().parents[1]; L = lambda d, k: json.loads((ROOT / "results" / d / f"{d}_{k}.json").read_text()); G = "EX-GC68"
VEL = L(G, "vel")
def F1(d, k, tmin):
    rec = L(d, k); r = rec["runs"]; sc = 1.5 if rec.get("grid") == "fine" else 1.0
    t = np.array(r["pair"]["t"]); y = np.array([a[0] - b[0] for a, b in zip(r["pair"]["Py"], r["one"]["Py"])]); m = t >= tmin * sc - 1e-9
    return float(np.linalg.lstsq(np.stack([np.ones(m.sum()), t[m], t[m] ** 2], 1), y[m], rcond=None)[0][1])
SRC = {(0.0, 0.1): (G, "PN2_L0_1"), (0.0, 0.2): (G, "PN2_L0_2"), (0.0, 0.3): (G, "PN2_L0_3"), (4.0, 0.1): (G, "PN2_L4_1"), (4.0, 0.2): (G, "PN2_L4_2"),
       (4.0, 0.3): (G, "PN2_L4_3"), (4.26, 0.1): (G, "PN2_L426_1"), (4.26, 0.2): (G, "PN2_L426_2"), (4.26, 0.3): ("EX-GC67", "PN2_L426_shal_3")}
out = {}
for tmin in (0.0, 2.0):
    for norm in ("nom", "E"):
        nf = lambda V, g: (1 / np.sqrt(1 - V * V)) if norm == "nom" else VEL[f"{g}_{V}"]["gamma_E"]
        rb = F1("EX-GC67", "PN2_L426_shal_0", tmin); rf = F1(G, "F_PN2_L426_0", tmin)
        Rb = {k: F1(*v, tmin) / rb * nf(k[1], "base") for k, v in SRC.items()}
        f4, f426 = F1(G, "F_PN2_L4_2", tmin) / rf * nf(0.2, "fine"), F1(G, "F_PN2_L426_2", tmin) / rf * nf(0.2, "fine")
        sl = {V: (Rb[(4.26, V)] - Rb[(4.0, V)]) / 0.26 for V in (0.1, 0.2, 0.3)}; sf = (f426 - f4) / 0.26
        out[f"tmin{tmin}_{norm}"] = dict(R={f"{k[0]}_{k[1]}": v for k, v in Rb.items()}, fine_R4=f4, fine_R426=f426,
            lamstar_V={V: 4 + (Rb[(4.0, V)] - 1) / abs(sl[V]) for V in sl}, lamstar_fine=4 + (f4 - 1) / abs(sf), slope_fine=sf, slope=sl,
            slope_ratio_3=sl[0.3] / sl[0.2], slope_ratio_1=sl[0.1] / sl[0.2], L0_ratio_3=(Rb[(0.0, 0.3)] - 1) / (Rb[(0.0, 0.2)] - 1), L0_ratio_1=(Rb[(0.0, 0.1)] - 1) / (Rb[(0.0, 0.2)] - 1),
            D3_nominalq={l: Rb[(l, 0.3)] - (1 + 2.25 * (Rb[(l, 0.2)] - 1)) for l in (0.0, 4.0, 4.26)})
out = json.loads(json.dumps(out, default=float)); (ROOT / "results/EX-GC68/recompute.json").write_text(json.dumps(out, indent=1))
for k, v in out.items():
    print(k, "lam*(V)", {a: round(b, 3) for a, b in v["lamstar_V"].items()}, "fine", round(v["lamstar_fine"], 3), "sr3", round(v["slope_ratio_3"], 3), "L0r3", round(v["L0_ratio_3"], 3), "sr1", round(v["slope_ratio_1"], 3), "L0r1", round(v["L0_ratio_1"], 3), "D3", {a: round(b, 4) for a, b in v["D3_nominalq"].items()})
