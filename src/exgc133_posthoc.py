"""EX-GC133 post hoc (NOT part of the frozen scoring): the eps = 0 reference W0 used scipy's periodic Delaunay of Y
without flips; for a few samples that complex is not fully Delaunay (1-2 flips), while every perturbed P-mid/P-exact
complex is flipped to Delaunay.  Here W0 is recomputed after flat flips for every record, and the forecast quantities
are re-read with that reference.  Registered scores are unchanged.  CVM, our construction.
  python src/exgc133_posthoc.py
"""
import json, os, sys
for k in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS"): os.environ[k] = "1"
from concurrent.futures import ProcessPoolExecutor
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
import exgc133 as E, exgc128_vac as V, exgc128_geom as Gm


def w0f(f):
    r = json.load(open(os.path.join(E.REC, f))); Y = E.points(r["sub"], r["L"], r["k"])
    cx, nf = Gm.flip_to_delaunay(V.base_complex(Y, r["L"]), E.FLAT)
    return f, nf, (E.Wcx(cx) if nf else r["W0"])


def main():
    fs = sorted(os.listdir(E.REC))
    with ProcessPoolExecutor(int(os.environ.get("MODELG_WORKERS", 4))) as ex: out = list(ex.map(w0f, fs))
    R = {}; bad = []
    for f, nf, w in out:
        r = json.load(open(os.path.join(E.REC, f)))
        if nf: bad.append(dict(rec=f, flips=nf, dW0=w - r["W0"]))
        r["W0"] = w; R.setdefault((r["sub"], r["L"]), []).append(r)
    T = {}
    for s in E.NS:
        for (L, ch, n) in E.combos():
            v = np.array([E.K_of(r, ch, n) for r in R[(s, L)]])
            T[f"{s}|L{L}|{ch}|{n}"] = dict(mean=float(v.mean()), sem=float(v.std(ddof=1) / np.sqrt(len(v))) if len(v) > 1 else 0.0, maxabs=float(np.abs(v).max()))
    q = lambda L, n, ch: 2 * np.pi * n * np.linalg.norm(E.CH[ch][1]) / L
    S = dict(A3_max=max(T[f"Pexact|L{L}|{ch}|{n}"]["maxabs"] for (L, ch, n) in E.combos()),
             A4_coeffs=[T[f"Pmid|L32|long_x(x)|{n}"]["mean"] / q(32, n, "long_x(x)") ** 2 for n in (1, 2, 4)],
             A5_values=[T["Pmid|L16|long_x(x)|1"]["mean"], T["Pmid|L32|long_x(x)|2"]["mean"], T["Pmid|L48|long_x(x)|3"]["mean"]],
             A6_ratio={ch: T[f"Pmid|L32|{ch}|1"]["mean"] / T[f"R|L32|{ch}|1"]["mean"] for ch in E.CH},
             Pmid_L48_q2={ch: T[f"Pmid|L48|{ch}|1"]["mean"] / q(48, 1, ch) ** 2 for ch in E.CH},
             Pmid_L16_q2={ch: T[f"Pmid|L16|{ch}|1"]["mean"] / q(16, 1, ch) ** 2 for ch in E.CH})
    res = dict(nonDelaunay_refs=bad, posthoc=S, table=T)
    json.dump(res, open(os.path.join(E.OUT, "EX-GC133_posthoc.json"), "w"), indent=1)
    print(json.dumps(dict(nonDelaunay_refs=bad, posthoc=S), indent=1))


if __name__ == "__main__":
    main()
