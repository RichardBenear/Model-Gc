"""EX-GC67 scoring -> results/EX-GC67/summary.json, gates exactly as spec/EX-GC67_plan.md (P1-P4, C1-C3), plus the
registered resolution / scalar-control readings. EXPLORATORY. Our construction; not LaViolette's Model G and not Chain
Theory."""
import json
from pathlib import Path
import numpy as np
ROOT = Path(__file__).resolve().parents[1]; OUT = ROOT / "results" / "EX-GC67"; G = "EX-GC67"
L = lambda d, k: json.loads((ROOT / "results" / d / f"{d}_{k}.json").read_text()); F = lambda d, k: L(d, k)["F1"]
R = lambda k, rest, V=0.2, rd=G: F(G, k) / F(rd, rest) / np.sqrt(1 - V * V)
band = lambda x, c, w: bool(abs(x - c) <= w)
res = {}
r = R("PN2_L426_k3_2", "PN2_L426_k3_0"); res["P1"] = dict(R=r, pred=1.000, tol=0.002, pass_=band(r, 1.000, 0.002))
r = R("P_L4_k3_2", "P_L4_k3_0"); res["P2"] = dict(R=r, pred=1.0046, tol=0.001, pass_=band(r, 1.0046, 0.001))
r = R("P_L426_k3_2", "P_L426_k3_0"); res["P3"] = dict(R=r, pred=0.9970, tol=0.0015, pass_=band(r, 0.9970, 0.0015))
rp = R("P_L4_shal_3", "P_shal_0", 0.3, "EX-GC64"); rn = R("PN2_L426_shal_3", "PN2_L426_shal_0", 0.3)
res["P4"] = dict(R_P=rp, pred_P=1.0070, tol_P=0.003, R_PN2=rn, pred_PN2=1.000, tol_PN2=0.004,
                 pass_P=band(rp, 1.0070, 0.003), pass_PN2=band(rn, 1.000, 0.004))
res["P4"]["pass_"] = res["P4"]["pass_P"] and res["P4"]["pass_PN2"]
b4 = R("P_L4_shal_2", "P_shal_0", rd="EX-GC64"); b0 = R("L0_shal_2", "P_shal_0", rd="EX-GC64")
f4 = R("F_P_L4_shal_2", "F_P_L4_shal_0"); f0 = R("F_L0_shal_2", "F_P_L4_shal_0"); dep = -0.00447
d4, d0 = f4 - b4, f0 - b0; ob, of = b4 - 1 - dep, f4 - 1 - dep
res["resolution"] = dict(base_L4=b4, fine_L4=f4, base_L0=b0, fine_L0=f0, D_L4=d4, D_L0=d0, D_diff=d4 - d0,
                         offset_base=ob, offset_fine=of, offset_ratio=of / ob,
                         reading=("scalar/matter sector" if abs(d4 - d0) <= 0.001 else ("shift discretisation" if abs(d0) < 0.001 else "mixed"))
                         + ("; offset shrinks ~O(a^2)" if abs(of / ob - 0.44) < 0.15 else "; offset does not shrink as O(a^2)"))
c1 = {"PN2_k3": F(G, "PN2_L426_k3_0") / F(G, "P_L4_k3_0") - 1, "P426_k3": F(G, "P_L426_k3_0") / F(G, "P_L4_k3_0") - 1,
      "PN2_shal": F(G, "PN2_L426_shal_0") / F("EX-GC64", "P_shal_0") - 1}
res["C1"] = dict(c1, pass_=bool(max(abs(v) for v in c1.values()) < 1e-3))
c2 = L(G, "C2"); res["C2"] = dict(ratio=c2["ratio_mid"], pass_=band(c2["ratio_mid"], 1, 0.01))
res["C3"] = dict(diff=F(G, "P_L4_shal_2") - F("EX-GC64", "P_shal_2"), pass_=bool(F(G, "P_L4_shal_2") == F("EX-GC64", "P_shal_2")))
res["core_h"] = sum(json.loads(p.read_text())["_meta"]["wall_s"] for p in OUT.glob("EX-GC67_*.json")) / 3600
(OUT / "summary.json").write_text(json.dumps(res, indent=1, default=float)); print(json.dumps(res, indent=1, default=float))
