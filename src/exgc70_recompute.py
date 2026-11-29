"""EX-GC70 recomputation -> results/EX-GC70/recompute.json. F1 by an explicit design matrix (full window and t >= 2) for every
R, slope and lambda*; energy drift re-summed from the stored components; Eb_weighted re-evaluated by a site-by-site link loop
on a random state (the run records do not store B, so the second path checks the formula, not the run's values). Shared:
records, builders, evolve, coupling. EXPLORATORY. Our construction; not LaViolette's Model G and not Chain Theory."""
import json, sys
from pathlib import Path
import numpy as np
sys.path.insert(0, str(Path(__file__).resolve().parent))
ROOT = Path(__file__).resolve().parents[1]; L = lambda d, k: json.loads((ROOT / "results" / d / f"{d}_{k}.json").read_text())
def F1(d, k, tmin):
    r = L(d, k)["runs"]; t = np.array(r["pair"]["t"]); y = np.array([a[0] - b[0] for a, b in zip(r["pair"]["Py"], r["one"]["Py"])]); m = t >= tmin - 1e-9
    return float(np.linalg.lstsq(np.stack([np.ones(m.sum()), t[m], t[m] ** 2], 1), y[m], rcond=None)[0][1])
rest = {0.5: ("EX-GC64", "P_shal_0"), 1.0: ("EX-GC64", "P_base_0"), 2.0: ("EX-GC64", "P_deep_0")}
out = {}
for tmin in (0.0, 2.0):
    R = lambda k, kap: F1("EX-GC70", k, tmin) / F1(*rest[kap], tmin) / np.sqrt(0.96)
    q = {0.5: R("RLq_shal_2", 0.5), 1.0: R("RLq_base_2", 1.0), 2.0: R("RLq_deep_2", 2.0)}; sl = (R("RLq_shal_2_L426", 0.5) - q[0.5]) / 0.26
    rl = {0.5: R("RL_shal_2", 0.5), 2.0: R("RL_deep_2", 2.0)}
    out[f"tmin_{tmin}"] = dict(R_RLq=q, depth_slope=(q[2.0] - q[0.5]) / 1.5, dRdlam=sl, lam_star=4 + (q[0.5] - 1) / abs(sl), R_RL=rl,
                               backreaction={k: q[k] - rl[k] for k in rl}, C3=F1("EX-GC70", "RLq_shal_0", tmin) / F1(*rest[0.5], tmin) - 1)
dr = {}
for r in ("P", "RL", "PN2", "RPN2"):
    h = L("EX-GC70", f"E_{r}"); tot = np.array([x["Em"] + x["Ei"] + x["Eb"] for x in h["hist"]]); dr[r] = float(np.max(np.abs(tot - tot[0])) / abs(h["Ei0"]))
out["drift_rel"] = dr
import exgc70 as E
rng = np.random.default_rng(7); n = 9; N = 1 + 0.05 * rng.standard_normal((n, n, n)); B = rng.standard_normal((3, n, n, n)); gB = rng.standard_normal((3, n, n, n)); lam, kap = 4.0, 0.03
tot = 0.0
for a in range(3):
    for x in range(1, n - 1):
        for y in range(1, n - 1):
            for z in range(1, n - 1):
                tot += gB[a, x, y, z] ** 2
    for x in range(n):
        for y in range(n):
            for z in range(n):
                nbx = lambda i, j, k: 0.5 * (N[i, j, k] + N[(i + (a == 0)) % n, (j + (a == 1)) % n, (k + (a == 2)) % n])
                p = (x, y, z)
                for ax in range(3):
                    qq = list(p); qq[ax] += 1
                    if qq[ax] >= n: continue
                    qq = tuple(qq); inn = lambda s: all(1 <= c <= n - 2 for c in s)
                    if inn(p) or inn(qq): tot += nbx(*p) * nbx(*qq) * (B[a][qq] - B[a][p]) ** 2
loop = -tot / (2 * lam * kap); vec = E.Eb_weighted(B, gB, N, lam, kap); out["Eb_loop_vs_vec_rel"] = abs(loop - vec) / abs(loop)
out = json.loads(json.dumps(out, default=float)); (ROOT / "results/EX-GC70/recompute.json").write_text(json.dumps(out, indent=1)); print(json.dumps(out, indent=1))
