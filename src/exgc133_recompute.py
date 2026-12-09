"""EX-GC133 recomputation (separate path from exgc133.score; shared dependency: exgc128 engine and the records).
(1) K from records by least squares over all four strains (W(e) - W0 = a e + b e^2 + c e^3 + d e^4 fit, K = 2b/L^2/0.5,
    the e -> 0 curvature) vs the scorer's central difference at e = 0.12; A1-A6 re-evaluated with the LS values.
(2) Pexact rebuilt for 3 samples at L32 without flips: each triangle re-embedded from its exact side lengths
    (Gram/embed route), W compared with W0 of the flat Poisson Delaunay.  CVM, our construction.
  python src/exgc133_recompute.py
"""
import json, os, sys
for k in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS"): os.environ[k] = "1"
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
import exgc133 as E, exgc128_vac as V, exgc128_geom as Gm


def K_ls(rec, ch, n):
    e = np.array([s * x for x in E.EPS for s in (1, -1)])
    y = np.array([rec["W"][f"{ch}|{n}|{x:+.2f}"] for x in e]) - rec["W0"]
    A = np.stack([e, e ** 2, e ** 3, e ** 4], 1); c = np.linalg.lstsq(A, y, rcond=None)[0]
    return 2 * c[1] / rec["L"] ** 2 / 0.5


def main():
    R = {}
    for f in os.listdir(E.REC):
        r = json.load(open(os.path.join(E.REC, f))); R.setdefault((r["sub"], r["L"]), []).append(r)
    T = {}
    for s in E.NS:
        for (L, ch, n) in E.combos():
            rs = R.get((s, L), [])
            if not rs: continue
            v = np.array([K_ls(r, ch, n) for r in rs]); c = np.array([E.K_of(r, ch, n) for r in rs])
            T[f"{s}|L{L}|{ch}|{n}"] = dict(mean=float(v.mean()), sem=float(v.std(ddof=1) / np.sqrt(len(v))) if len(v) > 1 else 0.0,
                                           maxabs=float(np.abs(v).max()), central_mean=float(c.mean()))
    q = lambda L, n, ch: 2 * np.pi * n * np.linalg.norm(E.CH[ch][1]) / L
    S = {}
    S["A1"] = all(T[f"R|L32|{ch}|1"]["mean"] >= 0.2 for ch in E.CH)
    S["A2"] = all(T[f"Pfix|L32|{ch}|1"]["mean"] >= max(0.2, 5 * T[f"Pfix|L32|{ch}|1"]["sem"]) for ch in E.CH)
    S["A3"] = max(T[f"Pexact|L{L}|{ch}|{n}"]["maxabs"] for (L, ch, n) in E.combos()) <= 1e-6
    lo = [T[f"Pmid|L32|long_x(x)|{n}"]["mean"] / q(32, n, "long_x(x)") ** 2 for n in (1, 2, 4)]
    qs = np.log([q(32, n, "long_x(x)") for n in (1, 2, 4)]); ks = np.log([abs(T[f"Pmid|L32|long_x(x)|{n}"]["mean"]) for n in (1, 2, 4)])
    sl = float(np.polyfit(qs, ks, 1)[0]); S["A4"] = all(-0.16 <= c <= -0.04 for c in lo) and 1.6 <= sl <= 2.4
    fq = [T["Pmid|L16|long_x(x)|1"]["mean"], T["Pmid|L32|long_x(x)|2"]["mean"], T["Pmid|L48|long_x(x)|3"]["mean"]]
    S["A5"] = all(abs(x / np.mean(fq) - 1) <= 0.4 for x in fq)
    S["A6"] = all(abs(T[f"Pmid|L32|{ch}|1"]["mean"]) <= 0.05 * T[f"R|L32|{ch}|1"]["mean"] for ch in E.CH)
    # (2) Pexact rebuild via exact side lengths, no flips
    reb = []
    for k in range(3):
        L = 32; Y = E.points("Pexact", L, k); W0 = E.Wcx(V.base_complex(Y, L))
        for (LL, ch, n) in E.combos():
            if LL != L or n != 1: continue
            xi, g, qq = E.phi(0.12, L, ch, n); X, _ = E.inv(Y, xi, L); X = np.mod(X, L); cx = V.base_complex(X, L)
            P2 = cx.P + xi(cx.P); l = lambda i, j: np.linalg.norm(P2[:, i] - P2[:, j], axis=1)
            cxe = Gm.Complex(np.mod(X + xi(X), L), cx.T, Gm.embed(l(0, 1), l(0, 2), l(1, 2)), box=L)
            reb.append(dict(k=k, ch=ch, dW=float(E.Wcx(cxe) - W0), W0=float(W0)))
    sc = json.load(open(os.path.join(E.OUT, "EX-GC133_results.json")))["scores"]
    out = dict(scores_LS={a: "pass" if v else "FAIL" for a, v in S.items()}, scores_match=all((sc[a] == "pass") == v for a, v in S.items()),
               A4_coeffs_LS=lo, A4_slope_LS=sl, A5_LS=fq, pexact_rebuild=reb, pexact_rebuild_max=max(abs(r["dW"]) for r in reb), table_LS=T)
    json.dump(out, open(os.path.join(E.OUT, "EX-GC133_recompute.json"), "w"), indent=1)
    print(json.dumps({k: v for k, v in out.items() if k not in ("table_LS", "pexact_rebuild")}, indent=1))


if __name__ == "__main__":
    main()
