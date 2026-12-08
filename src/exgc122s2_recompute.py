"""EX-GC122 Stage 2 separate recompute (EXPLORATORY; CVM, our construction). Written before the data.

Independent analysis path from the raw records (shared dependencies: the records themselves and
exgc122_cdt.align). Differences from the scorer:
- slopes: per-replica delta_2 against the arm's M0 replica mean, then a bootstrap over replicas of
  both M groups (2000 resamples) for the slope and the ratios, instead of the delta method;
- 1/Gamma: pooled WITHIN-replica covariance of the aligned bulk profiles (each replica centred on its
  own mean), pseudo-inverse with the constant mode projected out, nearest-neighbour terms averaged;
  bootstrap over replicas; no geff call;
- c_K: per-replica regressions of STr F on (N3, N0, K, 1), mean and SE across replicas;
- k0_ind / N_f: from move-type means, b = <dSTr per (2,6)> - 4 <dSTr per (2,3)>, with (6,2) and (3,2)
  moves sign-flipped and (4,4) moves excluded;
- B5: reweighting by bootstrap over replicas.
Writes recompute.json.
"""
import glob
import json
import math
import os
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
from exgc122_cdt import align  # noqa: E402

D = os.path.join(HERE, "..", "results", "EX-GC122", "stage2")
T, NBAR, MC1 = 64, 8000, 0.2 / 10.75
C2 = math.sqrt(3) / 4
rng = np.random.default_rng(20261207)


def load(arm, mi):
    out = []
    for f in sorted(glob.glob(os.path.join(D, f"run_{arm}_M{mi}_r*.json"))):
        r = json.load(open(f))
        if r.get("complete") and not r.get("stopped"):
            out.append(r)
        elif arm == "F" and not r.get("complete") and r.get("da", {}).get("blocks", 0) >= 400:
            out.append(r)   # deviation 2026-12-07 (before any F data were analysed): partial F records ended
                            # by the 40.9 in-run stop, >= 400 of 1000 measurement blocks, are kept
    return out


def keep(r):
    n3 = np.array(r["geo"]["N3"])
    return np.abs(n3 - NBAR) <= 0.02 * NBAR


def per_rep(recs, key, scale=1.0):
    return np.array([np.array(r["geo"][key], float)[keep(r)].mean() * scale for r in recs])


def slope_boot(arm):
    r0, r1 = load(arm, 0), load(arm, 1)
    if len(r0) < 2 or len(r1) < 2:
        return None
    a0, a1, x = per_rep(r0, "A2"), per_rep(r1, "A2"), per_rep(r0, "X", 1.0 / T)

    def s(i0, i1):
        return 2 * math.pi * (1 - a1[i1].mean() / a0[i0].mean()) / (MC1 * x[i0].mean())
    full = s(np.arange(len(a0)), np.arange(len(a1)))
    bs = np.array([s(rng.integers(0, len(a0), len(a0)), rng.integers(0, len(a1), len(a1))) for _ in range(2000)])
    return dict(slope=full, se=float(bs.std()), boot=bs)


def profiles(r):
    k = keep(r)
    return np.array([align(p) for p, kk in zip(r["geo"]["prof"], k) if kk], float)


def inv_gamma(groups):
    allP = np.vstack(groups)
    m = allP.mean(0)
    pk = m.max()
    bulk = np.where(m >= 0.05 * pk)[0]
    C = sum(np.cov(P[:, bulk].T) * (len(P) - 1) for P in groups) / (len(allP) - len(groups))
    n = len(bulk)
    Q = np.eye(n) - np.ones((n, n)) / n
    Pr = np.linalg.pinv(Q @ C @ Q, rcond=1e-8)
    v = [-Pr[a, a + 1] * (m[bulk[a]] + m[bulk[a + 1]]) / 2 for a in range(n - 1)
         if bulk[a + 1] == bulk[a] + 1 and m[bulk[a]] >= 0.5 * pk and m[bulk[a + 1]] >= 0.5 * pk]
    return float(np.mean(v))


def gamma_boot(recs):
    groups = [profiles(r) for r in recs]
    full = inv_gamma(groups)
    bs = [inv_gamma([groups[i] for i in rng.integers(0, len(groups), len(groups))]) for _ in range(300)]
    return dict(inv_gamma=full, se=float(np.std(bs)))


def main():
    out = {}
    calib = json.load(open(os.path.join(D, "calib.json")))
    # c_K per replica
    cks = []
    for r in load("E", 0):
        f = r["ferm"]
        X = np.column_stack([f["N3"], f["N0"], f["K"], np.ones(len(f["K"]))])
        cks.append(np.linalg.lstsq(X, np.array(f["STr"]), rcond=None)[0][2])
    cks = np.array(cks)
    out["c_K"] = dict(per_replica=cks.tolist(), mean=float(cks.mean()), se=float(cks.std(ddof=1) / math.sqrt(len(cks))))
    # k0_ind per flavour from move-type means
    uv = json.load(open(os.path.join(D, "run_UV.json")))["rows"]
    v26 = [r["dSTr"] * (1 if r["mt"] == 0 else -1) for r in uv if r["mt"] in (0, 1)]
    v23 = [r["dSTr"] * (1 if r["mt"] == 2 else -1) for r in uv if r["mt"] in (2, 3)]
    b = float(np.mean(v26) - 4 * np.mean(v23))
    eb = float(math.sqrt(np.var(v26, ddof=1) / len(v26) + 16 * np.var(v23, ddof=1) / len(v23)))
    out["k0_ind_per_flavour"] = dict(value=b, se=eb, n26=len(v26), n23=len(v23))
    # Gamma and slopes
    G = {}
    for a in ("E", "R", "F"):
        rr = load(a, 0)
        if len(rr) >= 2:
            G[a] = gamma_boot(rr)
    out["inv_gamma"] = G
    S = {a: slope_boot(a) for a in ("E", "R", "F")}
    out["slopes"] = {a: (dict(slope=v["slope"], se=v["se"]) if v else None) for a, v in S.items()}
    for a in ("R", "F"):
        if S.get(a) and S.get("E") and a in G:
            rb = S[a]["boot"] / S["E"]["boot"]
            out[f"ratio_{a}_E"] = dict(ratio=S[a]["slope"] / S["E"]["slope"], se=float(rb.std()),
                                       predicted=G["E"]["inv_gamma"] / G[a]["inv_gamma"],
                                       ci95=[float(np.percentile(rb, 2.5)), float(np.percentile(rb, 97.5))])
    if calib.get("phase2") and "F" in G:
        nf = calib["N_f"]
        out["B1"] = dict(measured=G["F"]["inv_gamma"], predicted=G["E"]["inv_gamma"] - nf * out["c_K"]["mean"])
        # B5 reweighting, bootstrap over replicas
        E0, E1 = load("E", 0), load("E", 1)

        def rows(r):
            ev = r["sweeps"]["every"]
            return [(s, r["geo"]["A2"][sw // ev - 1]) for sw, s, n3 in zip(r["ferm"]["sweep"], r["ferm"]["STr"], r["ferm"]["N3"])
                    if abs(n3 - NBAR) <= 0.02 * NBAR]
        g0, g1 = [rows(r) for r in E0], [rows(r) for r in E1]
        mu = np.mean([s for g in g0 + g1 for s, _ in g])

        def d2(i0, i1):
            num0 = sum(math.exp(nf * (s - mu)) * a for i in i0 for s, a in g0[i])
            den0 = sum(math.exp(nf * (s - mu)) for i in i0 for s, a in g0[i])
            num1 = sum(math.exp(nf * (s - mu)) * a for i in i1 for s, a in g1[i])
            den1 = sum(math.exp(nf * (s - mu)) for i in i1 for s, a in g1[i])
            return 2 * math.pi * (1 - (num1 / den1) / (num0 / den0))
        full = d2(range(len(g0)), range(len(g1)))
        bs = [d2(rng.integers(0, len(g0), len(g0)), rng.integers(0, len(g1), len(g1))) for _ in range(500)]
        out["B5_delta2"] = dict(reweighted=full, se=float(np.std(bs)))
    json.dump(out, open(os.path.join(D, "recompute.json"), "w"), indent=1, default=float)
    print(json.dumps(out, indent=1, default=float)[:3000])


if __name__ == "__main__":
    main()
