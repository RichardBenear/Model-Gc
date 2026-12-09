"""EX-GC128 separate recompute (CVM, our construction).

Stage 2: from the stored per-sample W, fit W(e) = W0 + b e + c e^2 by least squares over all five points
(e = 0, +-0.08, +-0.12) per sample, K = 2c / (L^2 cnorm); errors by bootstrap (2000 resamples, fixed seed);
Q4 slope from the interquartile range (robust spread) instead of the s.d.
Shared dependencies: the raw records (engine output). Different: estimator, error method, spread measure.
"""
import json, os, sys
import numpy as np

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
OUT = os.path.join(ROOT, "results", "EX-GC128")


def load2():
    d = os.path.join(OUT, "stage2", "records")
    data = {}
    for f in sorted(os.listdir(d)):
        r = json.load(open(os.path.join(d, f)))
        data.setdefault((r["sub"], r["L"]), []).extend(r["samples"])
    return data


def kfit(s, L, kind, j):
    es = np.array([0.0, 0.08, -0.08, 0.12, -0.12])
    w = np.array([s["W0"]] + [s["W"][f"{kind}|{j}|{e:+.2f}"] for e in es[1:]])
    A = np.stack([np.ones(5), es, es ** 2], 1)
    c = np.linalg.lstsq(A, w - s["W0"], rcond=None)[0][2]
    return 2 * c / (L * L * (1.0 if j == 0 else 0.5))


def boot(x, n=2000, seed=7):
    rng = np.random.default_rng(seed)
    if len(x) < 2:
        return 0.0
    return float(np.std([x[rng.integers(0, len(x), len(x))].mean() for _ in range(n)]))


def recompute2():
    data = load2()
    tab = {}
    for (sub, L), sm in data.items():
        for kind in ("cv", "sh"):
            for j in (0, 1, 2):
                k = np.array([kfit(s, L, kind, j) for s in sm])
                tab[f"{sub}|{L}|{kind}|{j}"] = dict(mean=float(k.mean()), err=boot(k), n=len(k))
    KR0 = abs(tab["R|32|cv|0"]["mean"])
    q1 = {f"{k}|{j}": tab[f"P|32|{k}|{j}"] for k in ("cv", "sh") for j in (1, 2)}
    res = dict(table=tab,
               G2=[tab[f"P|32|{k}|0"] for k in ("cv", "sh")],
               Q1=dict(rows=q1, zero=all(abs(r["mean"]) <= 3 * r["err"] for r in q1.values()),
                       max_err_over_KR0=max(r["err"] for r in q1.values()) / KR0),
               Q2_ratio=tab["R|32|cv|1"]["mean"] / tab["R|32|cv|0"]["mean"],
               Q3_z=abs(tab["S|32|cv|0"]["mean"]) / tab["S|32|cv|0"]["err"])
    iq = []
    for L in (16, 24, 32):
        k = np.concatenate([[kfit(s, L, kind, 0) for s in data[("P", L)]] for kind in ("cv", "sh")])
        q75, q25 = np.percentile(k, [75, 25])
        iq.append(float(q75 - q25))
    res["Q4_iqr"] = iq
    res["Q4_slope_iqr"] = float(np.polyfit(np.log([16, 24, 32]), np.log(iq), 1)[0])
    json.dump(res, open(os.path.join(OUT, "stage2", "EX-GC128_stage2_recompute.json"), "w"), indent=1)
    print(json.dumps({k: v for k, v in res.items() if k != "table"}, indent=1))


if __name__ == "__main__":
    {"stage2": recompute2}[sys.argv[1]]()
