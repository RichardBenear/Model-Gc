"""EX-GC122 Stage 1b recompute (EXPLORATORY; CVM, our construction). Separate path from
exgc122b_score.py; shares only the raw run records and exgc122_cdt.align.

Differences from the scorer:
- errors from the integrated autocorrelation time (Sokal window) instead of batch means;
  seeds pooled by inverse-variance weighting, with the seed difference reported separately;
- nbar_n and A_r(0) recomputed from the raw lists;
- B1 slope by an unweighted least-squares fit, and the FDT side checked two ways: the covariance,
  and direct reweighting of the M = 0 samples, <delta_2 e^(-M X')>/<e^(-M X')> at M = 0.05, 0.1;
- G_eff: precision matrix by solving with the bulk covariance restricted to the subspace
  orthogonal to the constant (eigen-decomposition, smallest mode dropped) instead of pinv(QCQ);
  1/Gamma as the median over blob pairs.
Usage: python src/exgc122b_recompute.py [dir]   -> recompute.json in the stage1b directory.
"""
import glob, json, math, os, sys
import numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from exgc122_cdt import align  # noqa: E402

D = sys.argv[1] if len(sys.argv) > 1 else os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "results", "EX-GC122", "stage1b")
T = 64


def tau_int(x):
    x = np.asarray(x, float) - np.mean(x)
    n = len(x)
    f = np.fft.rfft(x, 2 * n)
    ac = np.fft.irfft(f * np.conj(f))[:n] / (x.var() * n)
    t = 0.5
    for w in range(1, n):
        t += ac[w]
        if w >= 6 * t:
            break
    return max(t, 0.5)


def mean_err(x):
    x = np.asarray(x, float)
    return float(x.mean()), float(math.sqrt(2 * tau_int(x) * x.var() / len(x)))


def pool(vals):
    w = np.array([1 / e ** 2 for _, e in vals])
    m = float(sum(wi * v for wi, (v, _) in zip(w, vals)) / w.sum())
    return m, float(1 / math.sqrt(w.sum())), float(abs(vals[0][0] - vals[-1][0]))


def main():
    R = {}
    for fn in glob.glob(os.path.join(D, "run_*.json")):
        r = json.load(open(fn))
        k = [i for i, n in enumerate(r["N3"]) if abs(n - r["nbar"]) <= 0.02 * r["nbar"]]
        R[(r["coupling"], r["M"], r["seed_label"])] = dict(r=r, k=k, **{o: np.array(r[o], float)[k] for o in ("A1", "A2", "A3", "X", "N0", "N3")})
    z0 = [k for k in R if k[0] == "cnt" and k[1] == 0.0]
    nbn = float(np.concatenate([R[k]["X"] for k in z0]).mean() / T)
    A0 = {o: float(np.concatenate([R[k][o] for k in z0]).mean()) for o in ("A1", "A2", "A3")}
    out = dict(nbar_n=nbn, A_r0=A0, runs={})
    comb = {}
    for (cp, M) in sorted({(k[0], k[1]) for k in R}):
        row = {}
        for o in ("A1", "A2", "A3"):
            vals = [mean_err(2 * np.pi * (1 - R[(cp, M, s)][o] / A0[o])) for s in "AB" if (cp, M, s) in R]
            row["delta_" + o[1]] = pool(vals) if len(vals) == 2 else vals
        for o, f in (("XT", lambda d: d["X"] / T), ("N0N3", lambda d: d["N0"] / d["N3"]), ("A1", lambda d: d["A1"]), ("A2", lambda d: d["A2"]), ("A3", lambda d: d["A3"])):
            vals = [mean_err(f(R[(cp, M, s)])) for s in "AB" if (cp, M, s) in R]
            row[o] = pool(vals) if len(vals) == 2 else vals
        row["M_plan"] = float(np.mean([R[(cp, M, s)]["r"]["Mc"] * nbn if cp == "cnt" else M for s in "AB" if (cp, M, s) in R]))
        comb[(cp, M)] = row
        out["runs"][f"{cp}_M{M:.2f}"] = row
    rc = {}
    if ("len", 0.4) in comb:
        rc["B0_z"] = {o: (comb[("len", 0.4)][o][0] - comb[("cnt", 0.0)][o][0]) /
                      math.hypot(max(comb[("len", 0.4)][o][1], comb[("len", 0.4)][o][2] / 2), max(comb[("cnt", 0.0)][o][1], comb[("cnt", 0.0)][o][2] / 2))
                      for o in ("A1", "A2", "A3", "XT", "N0N3")}
    small = [M for M in (0.0, 0.05, 0.1) if ("cnt", M) in comb]
    if len(small) == 3:
        x = np.array([comb[("cnt", M)]["M_plan"] for M in small])
        y = np.array([comb[("cnt", M)]["delta_2"][0] for M in small])
        rc["slope_unweighted"] = float(np.polyfit(x, y, 1)[0])
        d2 = np.concatenate([2 * np.pi * (1 - R[k]["A2"] / A0["A2"]) for k in z0])
        xp = np.concatenate([R[k]["X"] / nbn for k in z0])
        rc["fdt_cov"] = float(-np.cov(d2, xp)[0, 1])
        rw = {}
        for M in (0.05, 0.1):
            w = np.exp(-M * (xp - xp.mean()))
            rw[str(M)] = float((d2 * w).sum() / w.sum() - d2.mean())
        rc["fdt_reweight_delta2"] = rw
        rc["measured_delta2"] = {str(M): comb[("cnt", M)]["delta_2"][0] for M in small}
    # G_eff, alternative linear algebra
    P = []
    n3 = []
    for k in z0:
        r = R[k]["r"]
        P += [align(r["prof"][i]) for i in R[k]["k"]]
        n3 += [r["N3"][i] for i in R[k]["k"]]
    if P:
        P = np.array(P, float)
        m = P.mean(0)
        b = np.where(m >= 0.05 * m.max())[0]
        C = np.cov(P[:, b].T)
        n = len(b)
        Q = np.eye(n) - np.ones((n, n)) / n
        ev, U = np.linalg.eigh(Q @ C @ Q)
        keep = ev > ev.max() * 1e-9
        Pr = (U[:, keep] / ev[keep]) @ U[:, keep].T
        v = [-Pr[a, a + 1] * (m[b[a]] + m[b[a + 1]]) / 2 for a in range(n - 1)
             if m[b[a]] >= 0.5 * m.max() and m[b[a + 1]] >= 0.5 * m.max()]
        gi = float(np.median(v))
        dt = (np.mean(n3) / (6 * math.sqrt(2))) / (math.sqrt(3) / 4 * m.sum())
        rc["geff"] = dict(inv_gamma_median=gi, gamma=1 / gi, dt=float(dt), gr_slope=float((1 / gi) * (math.sqrt(3) / 4) / (2 * dt ** 2)))
        if "slope_unweighted" in rc:
            rc["ratio_slope_over_gr"] = rc["slope_unweighted"] / rc["geff"]["gr_slope"]
    allM = [M for M in (0.0, 0.05, 0.1, 0.2, 0.4) if ("cnt", M) in comb]
    rc["delta2_curve"] = {str(M): comb[("cnt", M)]["delta_2"] for M in allM}
    out["recompute"] = rc
    json.dump(out, open(os.path.join(D, "recompute.json"), "w"), indent=1, default=float)
    print(json.dumps(rc, indent=1, default=float))


if __name__ == "__main__":
    main()
