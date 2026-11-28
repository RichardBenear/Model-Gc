"""EX-GC68 scoring -> results/EX-GC68/summary.json, exactly as spec/EX-GC68_plan.md (P1-P5, C1-C4, readings), primary
estimator (full window) and nominal-V normalisation, with the gamma_E / <v> repeats. EXPLORATORY. Our construction; not
LaViolette's Model G and not Chain Theory."""
import json
from pathlib import Path
import numpy as np
ROOT = Path(__file__).resolve().parents[1]; OUT = ROOT / "results" / "EX-GC68"; G = "EX-GC68"
L = lambda d, k: json.loads((ROOT / "results" / d / f"{d}_{k}.json").read_text()); F = lambda d, k: L(d, k)["F1"]
VEL = L(G, "vel"); band = lambda x, c, w: bool(abs(x - c) <= w)
REST = {"base": ("EX-GC67", "PN2_L426_shal_0"), "fine": (G, "F_PN2_L426_0")}
def R(k, V, grid="base", norm="nom", d=G):
    r = F(d, k) / F(*REST[grid])
    return r / np.sqrt(1 - V * V) if norm == "nom" else r * VEL[f"{grid}_{V}"]["gamma_E"]
SRC = {(0.0, 0.1): "PN2_L0_1", (0.0, 0.2): "PN2_L0_2", (0.0, 0.3): "PN2_L0_3", (4.0, 0.1): "PN2_L4_1", (4.0, 0.2): "PN2_L4_2", (4.0, 0.3): "PN2_L4_3",
       (4.26, 0.1): "PN2_L426_1", (4.26, 0.2): "PN2_L426_2"}
def Rb(lam, V, norm):
    return R("PN2_L426_shal_3", V, norm=norm, d="EX-GC67") if (lam, V) == (4.26, 0.3) else R(SRC[(lam, V)], V, norm=norm)
res = {}
for norm in ("nom", "E"):
    o = {}; vsq = (lambda V: V * V) if norm == "nom" else (lambda V: VEL[f"base_{V}"]["v_k"] ** 2)
    o["R_base"] = {f"{l}_{V}": Rb(l, V, norm) for l in (0.0, 4.0, 4.26) for V in (0.1, 0.2, 0.3)}
    sb = (Rb(4.26, 0.2, norm) - Rb(4.0, 0.2, norm)) / 0.26
    rf4, rf426 = R("F_PN2_L4_2", 0.2, "fine", norm), R("F_PN2_L426_2", 0.2, "fine", norm); sf = (rf426 - rf4) / 0.26
    o["A"] = dict(base_R4=Rb(4.0, 0.2, norm), base_R426=Rb(4.26, 0.2, norm), fine_R4=rf4, fine_R426=rf426, Delta4=rf4 - Rb(4.0, 0.2, norm),
                  slope_base=sb, slope_fine=sf, lamstar_base=4 + (Rb(4.0, 0.2, norm) - 1) / abs(sb), lamstar_fine=4 + (rf4 - 1) / abs(sf))
    sl = {V: (Rb(4.26, V, norm) - Rb(4.0, V, norm)) / 0.26 for V in (0.1, 0.2, 0.3)}
    q1, q3 = vsq(0.1) / vsq(0.2), vsq(0.3) / vsq(0.2)
    o["B"] = dict(slope=sl, slope_ratio_1=sl[0.1] / sl[0.2], slope_ratio_3=sl[0.3] / sl[0.2], q1=q1, q3=q3,
                  L0_ratio_1=(Rb(0, 0.1, norm) - 1) / (Rb(0, 0.2, norm) - 1), L0_ratio_3=(Rb(0, 0.3, norm) - 1) / (Rb(0, 0.2, norm) - 1),
                  D3={l: Rb(l, 0.3, norm) - (1 + q3 * (Rb(l, 0.2, norm) - 1)) for l in (0.0, 4.0, 4.26)},
                  D1={l: Rb(l, 0.1, norm) - (1 + q1 * (Rb(l, 0.2, norm) - 1)) for l in (0.0, 4.0, 4.26)})
    res[norm] = o
n, A, B = res["nom"], res["nom"]["A"], res["nom"]["B"]
res["P1"] = dict(R=A["base_R426"], pass_=band(A["base_R426"], 1.000, 0.002))
res["P2"] = dict(Delta=A["Delta4"], pass_=band(A["Delta4"], 0.0010, 0.0007))
res["P3"] = dict(base=A["slope_base"], fine=A["slope_fine"], pass_=band(A["slope_fine"], A["slope_base"], 0.003))
res["P4"] = dict(r1=B["slope_ratio_1"], r3=B["slope_ratio_3"], pass_=band(B["slope_ratio_1"], 0.25, 0.05) and band(B["slope_ratio_3"], 2.25, 0.25))
res["P5"] = dict(r1=B["L0_ratio_1"], r3=B["L0_ratio_3"], pass_=band(B["L0_ratio_1"], 0.25, 0.03) and band(B["L0_ratio_3"], 2.25, 0.10))
dl = A["lamstar_fine"] - A["lamstar_base"]
res["reading_lamstar"] = dict(base=A["lamstar_base"], fine=A["lamstar_fine"], diff=dl,
                              reading="resolution-stable" if abs(dl) < 0.05 else ("lattice (toward 4)" if (A["lamstar_base"] - 4) - (A["lamstar_fine"] - 4) > 0.1 else "mixed"))
D = B["D3"]
res["reading_D3"] = dict(D=D, reading="scalar/matter or readout" if abs(D[0.0] - D[4.0]) <= 0.0015 else ("shift" if abs(D[0.0]) < 0.0015 else "mixed"))
c1 = F(G, "PN2_L4_0") / F("EX-GC67", "PN2_L426_shal_0") - 1; res["C1"] = dict(rel=c1, pass_=bool(abs(c1) < 1e-4))
c2 = F(G, "PN2_L0_2") / F("EX-GC67", "L0_shal_2") - 1; res["C2"] = dict(rel=c2, pass_=bool(abs(c2) < 1e-6))
c3 = max(abs(v["v_k"] - v["v_x"]) for k, v in VEL.items() if isinstance(v, dict) and "v_k" in v); res["C3"] = dict(max=c3, pass_=bool(c3 < 1e-3))
c4 = F(G, "PN2_L4_2") / F("EX-GC66", "PN2_shal_2") - 1; res["C4"] = dict(rel=c4, pass_=bool(abs(c4) < 1e-12))
res["core_h"] = sum(json.loads(p.read_text())["_meta"]["wall_s"] for p in OUT.glob("EX-GC68_*.json")) / 3600
(OUT / "summary.json").write_text(json.dumps(res, indent=1, default=float)); print(json.dumps(res, indent=1, default=float))
