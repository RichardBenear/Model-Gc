"""EX-GC133 Stage E recompute: per-flavour sums from raw records, 10% trimmed mean (bootstrap SE, 2000, seed 135) and
median; E1-E2 re-evaluated; W for sample 0 at eps 0 and +0.3 with SuperLU instead of CHOLMOD (independent factorisation library; the full
block-matrix route was too slow in 4D and was dropped after the first attempt timed out).
CVM, our construction."""
import os
for k in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS"): os.environ[k] = "1"
import json, sys
import numpy as np
from scipy.stats import trim_mean
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
import exgc133e as G, exgc133g as D


def _slu(a):
    e, m = a; G._chol = None; U = D.U_of(0); B = D.L * G.strain(e, "off", 4); cx = G.complex_for("P", U, D.L, B); Ms, _ = G.whitney(cx, B)
    return e, m, G.W_fast(cx, Ms, [m])[m]


def main():
    g = json.load(open(os.path.join(D.OUT, "gates.json"))); kr, kinf = g["KR"]["4"], g["KR"]["10"]
    recs = [json.load(open(os.path.join(D.REC, f))) for f in sorted(os.listdir(D.REC))]
    v = []
    for r in recs:
        s = sum(c * (r["W"]["+0.30"][i] + r["W"]["-0.30"][i] - 2 * r["W"]["+0.00"][i]) for i, c in enumerate(D.C)); v.append(s / 0.09 / 256)
    v = np.array(v); rng = np.random.default_rng(135); tm = trim_mean(v, 0.1)
    bs = float(np.std([trim_mean(rng.choice(v, len(v)), 0.1) for _ in range(2000)]))
    S = dict(E1=bool(abs(tm) <= 3 * bs + abs(kr - kinf)), E2=bool(kr - tm >= 5 * bs))
    from concurrent.futures import ProcessPoolExecutor
    with ProcessPoolExecutor(4) as ex: res = list(ex.map(_slu, [(e, m) for e in (0.0, 0.3) for m in D.MS]))
    dev = max(abs(w / recs[0]["W"][f"{e:+.2f}"][D.MS.index(m)] - 1) for (e, m, w) in res)
    sc = json.load(open(os.path.join(D.OUT, "EX-GC133E_results.json")))["scores"]
    out = dict(scores=S, match={k: (sc[k] == "pass") == x for k, x in S.items()}, trimmed=float(tm), boot_se=bs, median=float(np.median(v)), superLU_max_rel_dev=dev)
    json.dump(out, open(os.path.join(D.OUT, "EX-GC133E_recompute.json"), "w"), indent=1); print(out)


if __name__ == "__main__":
    main()
