# EX-GC122 Stage 2 DEVELOPMENT script (not scored; run before the go-ahead, disclosed in spec/EX-GC122_stage2_plan.md). Outputs in results/EX-GC122/stage2/dev/.
import json, numpy as np
for fn in ("moves_4000.json", "movesS_8000.json"):
    d = json.load(open(fn)); MS = np.array(d["MS"]); R = d["rec"]
    X = np.array([[r["dN3"], r["dN0"]] for r in R], float); F = np.array([r["dF"] for r in R])
    print(fn, "moves", len(R))
    # per-mass dF/dN0 and differences relative to the smallest mass (cancels the big constant)
    base = F[:, 0]
    for j, m in enumerate(MS):
        c, *_ = np.linalg.lstsq(X, F[:, j] - base, rcond=None)
        res = F[:, j] - base - X @ c
        # bootstrap error
        bs = []
        rng = np.random.default_rng(1)
        for _ in range(300):
            i = rng.integers(0, len(R), len(R)); cc, *_ = np.linalg.lstsq(X[i], (F[i, j]-base[i]), rcond=None); bs.append(cc[1])
        print(f"  m {m}: d/dN0 [F(m)-F(m0)] = {c[1]:+.5f} +- {np.std(bs):.5f}   continuum -(|m|-|m0|)/3 = {-(m-MS[0])/3:+.5f}   d/dN3 {c[0]:+.5f}  resid sd {res.std():.5f}")
