"""EX-GC122 Stage 1b scorer (EXPLORATORY; CVM, our construction). Frozen before the run.

Implements the forecasts of spec/EX-GC122_stage1b_plan.md with the definitions of
spec/EX-GC122_stage1b_prerun.md. Reads results/EX-GC122/stage1b/run_*.json and base_*.json;
writes results/EX-GC122/stage1b/score.json.

Definitions
- Samples kept: N3 within 2% of 16,000.
- nbar_n = <X>/T over the coupling-(ii) M = 0 runs. Plan's M for a coupling-(ii) run = Mc * nbar_n.
- A_r(0) = mean of the t-averaged A_r over the coupling-(ii) M = 0 runs (both seeds).
  delta_r = 2 pi (1 - A_r / A_r(0)); local delta = 2 pi - q pi / 3 with q = A_1 (both reported).
- Per run: mean and error from 10 batch means. Two seeds combined: mean of the seed means,
  error = max(sqrt(eA^2 + eB^2)/2, |mA - mB|/2).
- B0: coupling (i) M = 0.4 vs coupling (ii) M = 0, for A1, A2, A3, X/T, N0/N3: every |z| <= 2.
- B1: slope of delta_2 vs M by weighted least squares over M in {0, 0.05, 0.1}; FDT slope =
  -Cov(delta_2, X/nbar_n) from the M = 0 samples, pooled over seeds, error by 10-block jackknife
  per seed combined; pass if |s - s_FDT| <= 2 sqrt(es^2 + eF^2).
- B2: point estimates of delta_2 increase strictly over M = 0, .05, .1, .2, .4, and a weighted
  linear fit over M <= 0.2 leaves every residual within 2 sigma.
- B3: GR slope = exgc122b_geff on the coupling-(ii) M = 0 records; pass if s / GR is outside [0.5, 2].
- C1: no failure in any base or run record.
"""
import glob
import json
import math
import os
import sys

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import exgc122b_geff as GE  # noqa: E402

D = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "results", "EX-GC122", "stage1b")
T = 64
OBS = ("A1", "A2", "A3", "XT", "N0N3")


def kept(r):
    return [i for i, n in enumerate(r["N3"]) if abs(n - r["nbar"]) <= 0.02 * r["nbar"]]


def series(r):
    k = kept(r)
    return dict(A1=np.array(r["A1"])[k], A2=np.array(r["A2"])[k], A3=np.array(r["A3"])[k],
                XT=np.array(r["X"], float)[k] / T, N0N3=np.array(r["N0"], float)[k] / np.array(r["N3"], float)[k],
                X=np.array(r["X"], float)[k])


def bmean(x, nb=10):
    L = len(x) // nb
    b = np.array([x[j * L:(j + 1) * L].mean() for j in range(nb)])
    return float(x.mean()), float(b.std(ddof=1) / math.sqrt(nb))


def comb(pairs):
    (ma, ea), (mb, eb) = pairs
    return (ma + mb) / 2, max(math.sqrt(ea ** 2 + eb ** 2) / 2, abs(ma - mb) / 2)


def wfit(x, y, e):
    x, y, e = map(np.asarray, (x, y, e))
    w = 1 / e ** 2
    A = np.vstack([np.ones_like(x), x]).T
    cov = np.linalg.inv(A.T @ (A * w[:, None]))
    p = cov @ (A.T @ (w * y))
    return p, cov


def fdt(s, A20, nbn, nb=10):
    d2 = 2 * np.pi * (1 - s["A2"] / A20)
    xp = s["X"] / nbn
    c = -float(np.cov(d2, xp)[0, 1])
    L = len(d2) // nb
    jk = []
    for j in range(nb):
        m = np.ones(len(d2), bool)
        m[j * L:(j + 1) * L] = False
        jk.append(-float(np.cov(d2[m], xp[m])[0, 1]))
    jk = np.array(jk)
    return c, float(math.sqrt((nb - 1) / nb * ((jk - jk.mean()) ** 2).sum()))


def main():
    R = {}
    for fn in glob.glob(os.path.join(D, "run_*.json")):
        r = json.load(open(fn))
        R[(r["coupling"], r["M"], r["seed_label"])] = r
    bases = [json.load(open(f)) for f in glob.glob(os.path.join(D, "base_*.json"))]
    S = {k: series(r) for k, r in R.items()}
    z0 = [k for k in R if k[0] == "cnt" and k[1] == 0.0]
    nbn = float(np.mean(np.concatenate([S[k]["XT"] for k in z0])))
    A0 = {o: float(np.mean(np.concatenate([S[k][o] for k in z0]))) for o in ("A1", "A2", "A3")}
    out = dict(nbar_n=nbn, nbar_n_used_in_runs=R[z0[0]]["nbar_n_used"], A_r0=A0, runs={})
    per = {}
    for k, r in sorted(R.items()):
        s = S[k]
        Meff = r["Mc"] * nbn if k[0] == "cnt" else r["M"]
        row = dict(M_nominal=r["M"], M_plan=Meff, kept=len(s["A1"]), complete=r["complete"],
                   c1_fails=r["c1"]["fails"], wall_s=r["wall_s"],
                   acc_particle=r["acc"]["particle"]["acc"] / max(r["acc"]["particle"]["tried"], 1))
        for o in OBS:
            row[o] = bmean(s[o])
        for i, o in enumerate(("A1", "A2", "A3")):
            d = 2 * np.pi * (1 - s[o] / A0[o])
            row[f"delta_{i + 1}"] = bmean(d)
        row["delta_local"] = bmean(2 * np.pi - s["A1"] * np.pi / 3)
        out["runs"][f"{k[0]}_M{k[1]:.2f}_{k[2]}"] = row
        per[k] = row
    sc = {}
    # combined over seeds
    C = {}
    for cp, M in sorted({(k[0], k[1]) for k in per}):
        if all((cp, M, s) in per for s in "AB"):
            C[(cp, M)] = {q: comb([per[(cp, M, s)][q] for s in "AB"])
                          for q in OBS + ("delta_1", "delta_2", "delta_3", "delta_local")}
            C[(cp, M)]["M_plan"] = float(np.mean([per[(cp, M, s)]["M_plan"] for s in "AB"]))
    out["combined"] = {f"{cp}_M{M:.2f}": v for (cp, M), v in C.items()}
    if ("len", 0.4) in C and ("cnt", 0.0) in C:
        zz = {o: (C[("len", 0.4)][o][0] - C[("cnt", 0.0)][o][0]) / math.hypot(C[("len", 0.4)][o][1], C[("cnt", 0.0)][o][1])
              for o in OBS}
        sc["B0"] = dict(z=zz, passed=bool(all(abs(v) <= 2 for v in zz.values())))
    small = [M for M in (0.0, 0.05, 0.1) if ("cnt", M) in C]
    if len(small) == 3:
        x = [C[("cnt", M)]["M_plan"] for M in small]
        y = [C[("cnt", M)]["delta_2"][0] for M in small]
        e = [C[("cnt", M)]["delta_2"][1] for M in small]
        p, cov = wfit(x, y, e)
        s_, es = float(p[1]), float(math.sqrt(cov[1, 1]))
        f = [fdt(S[("cnt", 0.0, sd)], A0["A2"], nbn) for sd in "AB" if ("cnt", 0.0, sd) in S]
        sF = float(np.mean([a for a, _ in f]))
        eF = max(math.sqrt(sum(b ** 2 for _, b in f)) / len(f), abs(f[0][0] - f[-1][0]) / 2)
        sc["B1"] = dict(slope=s_, slope_err=es, fdt=sF, fdt_err=eF, fdt_seeds=f,
                        passed=bool(abs(s_ - sF) <= 2 * math.hypot(es, eF)))
        allM = [M for M in (0.0, 0.05, 0.1, 0.2, 0.4) if ("cnt", M) in C]
        d2 = [C[("cnt", M)]["delta_2"][0] for M in allM]
        mono = bool(len(allM) == 5 and all(b > a for a, b in zip(d2, d2[1:])))
        lin = [M for M in (0.0, 0.05, 0.1, 0.2) if ("cnt", M) in C]
        xl = [C[("cnt", M)]["M_plan"] for M in lin]
        yl = [C[("cnt", M)]["delta_2"][0] for M in lin]
        el = [C[("cnt", M)]["delta_2"][1] for M in lin]
        pl, _ = wfit(xl, yl, el)
        res = [(yy - pl[0] - pl[1] * xx) / ee for xx, yy, ee in zip(xl, yl, el)]
        sc["B2"] = dict(delta_2=dict(zip(map(str, allM), d2)), monotone=mono, lin_resid_sigma=res,
                        passed=bool(mono and all(abs(v) <= 2 for v in res)))
        g = GE.geff([R[k] for k in z0])
        ratio = s_ / g["gr_slope_ddelta_dM"]
        sc["B3"] = dict(slope=s_, gr_slope=g["gr_slope_ddelta_dM"], ratio=ratio, geff=g,
                        passed=bool(ratio < 0.5 or ratio > 2.0))
    fails = [k for k, r in R.items() if r["c1"]["fails"]] + [b["seed_label"] for b in bases if b["c1"]["fails"]]
    sc["C1"] = dict(passed=not fails, fails=[str(f) for f in fails], runs=len(R), bases=len(bases))
    out["scores"] = sc
    json.dump(out, open(os.path.join(D, "score.json"), "w"), indent=1, default=float)
    for k, v in sc.items():
        print(k, {a: b for a, b in v.items() if a not in ("geff",)})


if __name__ == "__main__":
    main()
