"""EX-GC133 Stage B recompute: separate estimators from the raw records (central-difference curvature at eps +-0.1,
robust spreads 1.4826*MAD), B1-B5 re-evaluated; block-matrix W for 4 L8 samples at eps +-0.1 diag vs records.
CVM, our construction.   python src/exgc133b_recompute.py"""
import json, os, sys
for k in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS"): os.environ[k] = "1"
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
import exgc133b as E, exgc133b_run as D


def rsd(x): x = np.asarray(x); return 1.4826 * float(np.median(np.abs(x - np.median(x))))


def main():
    R = D.load(); one = np.eye(4); S, rep = {}, {}
    Kc = lambda r, ch, w: (D.dW(r, ch, 0.1, w) + D.dW(r, ch, -0.1, w)) / 0.01
    KR = {(L, ch): Kc(R[("R", L)][0], ch, D.C) for L in (8, 10) for ch in D.CHS}; rep["K_R_central"] = {f"{L}|{c}": v for (L, c), v in KR.items()}
    S["B1"] = all(abs(KR[(L, "diag")]) >= 0.005 and abs(KR[(L, "diag")]) >= 2 * abs(KR[(L, "off")]) for L in (8, 10))
    b2 = b3 = True; sd = {}; m = []
    for L in (8, 10):
        rs = R[("P", L)]
        for ch in D.CHS:
            K = np.array([Kc(r, ch, D.C) for r in rs]); se = K.std(ddof=1) / np.sqrt(len(K)); b2 &= abs(K.mean()) <= 3 * se
            pv = [D.dW(r, ch, 0.1, D.C) for r in rs]; s5 = [D.dW(r, ch, 0.1, one[0]) for r in rs]; s14 = [D.dW(r, ch, 0.1, one[3]) for r in rs]
            b3 &= rsd(pv) / rsd(s5) <= 1e-3; sd[(L, ch)] = rsd(pv); m.append(rsd(s14) / rsd(s5))
            rep[f"{L}|{ch}"] = dict(Kmean=float(K.mean()), sem=float(se), robust_ratio=rsd(pv) / rsd(s5))
    S["B2"], S["B3"] = bool(b2), bool(b3)
    rep["B4"] = {ch: sd[(10, ch)] / sd[(8, ch)] for ch in D.CHS}; S["B4"] = all(0.5 <= v <= 0.93 for v in rep["B4"].values())
    rep["B5"] = m; S["B5"] = all(0.97 <= v <= 1.05 for v in m)
    dev = 0.0
    for r in R[("P", 8)][:4]:
        U = D.U_of("P", 8, r["k"])
        for e in (0.1, -0.1):
            B = 8 * E.strain(e, "diag"); cx = E.complex_for("P", U, 8, B); Ms, ds, _ = E.operators(cx, B)
            W = E.W_many(Ms, ds, D.MS); dev = max(dev, max(abs(W[mm] / r["W"][f"diag|{e:+.2f}"][i] - 1) for i, mm in enumerate(D.MS)))
    rep["blockW_max_rel_dev"] = dev
    sc = json.load(open(os.path.join(D.OUT, "EX-GC133B_results.json")))["scores"]
    out = dict(scores=S, scores_match={k: (sc[k] == "pass") == v for k, v in S.items()}, report=rep)
    json.dump(out, open(os.path.join(D.OUT, "EX-GC133B_recompute.json"), "w"), indent=1, default=float); print(json.dumps(out, indent=1, default=float))


if __name__ == "__main__":
    main()
