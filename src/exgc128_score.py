"""EX-GC128 scorer (CVM, our construction). Frozen before production.

Stage 2: K(q) per unit area = <W(e) + W(-e) - 2 W(0)> / (e^2 L^2 c), c = 1 (q = 0) or 1/2 (q != 0, mean cos^2).
Primary e = 0.12 (pre-production amendment; e = 0.08 reported). Errors: sample s.d. / sqrt(n).
  G2: |K_P(0)| <= 3 sigma, both directions, L = 32.
  Q1: K_P(q1), K_P(q2), both directions, L = 32: |K| <= 3 sigma each, and sigma <= 0.01 |K_R(0, cv)| (else UNRESOLVED).
  Q2: |K_R(q1, cv) / K_R(0, cv) - 1| <= 0.1 at L = 32.
  Q3: |K_S(0, cv)| >= 10 sigma at L = 32.
  Q4: per-sample s.d. of K_P(0) (both directions pooled) vs L = 16, 24, 32: log-log slope in [-1.15, -0.85].
"""
import json, os, sys
import numpy as np

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
OUT = os.path.join(ROOT, "results", "EX-GC128")
EPS = 0.12


def load2():
    d = os.path.join(OUT, "stage2", "records")
    data = {}
    for f in sorted(os.listdir(d)):
        r = json.load(open(os.path.join(d, f)))
        data.setdefault((r["sub"], r["L"]), []).extend(r["samples"])
    return data


def kvals(samples, L, kind, j, e):
    c = 1.0 if j == 0 else 0.5
    return np.array([(s["W"][f"{kind}|{j}|{+e:+.2f}"] + s["W"][f"{kind}|{j}|{-e:+.2f}"] - 2 * s["W0"]) / (e * e * L * L * c)
                     for s in samples])


def summary(data, e=EPS):
    out = {}
    for (sub, L), sm in sorted(data.items()):
        for kind in ("cv", "sh"):
            for j in (0, 1, 2):
                k = kvals(sm, L, kind, j, e)
                n = len(k)
                out[f"{sub}|{L}|{kind}|{j}"] = dict(n=n, mean=float(k.mean()), sd=float(k.std(ddof=1)) if n > 1 else 0.0,
                                                   sem=float(k.std(ddof=1) / np.sqrt(n)) if n > 1 else 0.0)
    return out


def score2():
    data = load2()
    S = summary(data)
    S08 = summary(data, 0.08)
    g = lambda sub, L, kind, j: S[f"{sub}|{L}|{kind}|{j}"]
    sc = {}
    # G2
    rows = [g("P", 32, k, 0) for k in ("cv", "sh")]
    sc["G2"] = dict(values=rows, pass_=all(abs(r["mean"]) <= 3 * r["sem"] for r in rows))
    # Q1
    KR0 = abs(g("R", 32, "cv", 0)["mean"])
    rows = {f"{k}|{j}": g("P", 32, k, j) for k in ("cv", "sh") for j in (1, 2)}
    zero = all(abs(r["mean"]) <= 3 * r["sem"] for r in rows.values())
    resolved = all(r["sem"] <= 0.01 * KR0 for r in rows.values())
    sc["Q1"] = dict(values=rows, KR0=KR0, max_sem_over_KR0=max(r["sem"] for r in rows.values()) / KR0,
                    verdict="pass" if (zero and resolved) else ("UNRESOLVED" if zero else "FAIL"))
    # Q2
    ratio = g("R", 32, "cv", 1)["mean"] / g("R", 32, "cv", 0)["mean"]
    sc["Q2"] = dict(KR0=g("R", 32, "cv", 0)["mean"], KRq1=g("R", 32, "cv", 1)["mean"], ratio=ratio,
                    pass_=bool(abs(ratio - 1) <= 0.1 and KR0 != 0))
    # Q3
    r = g("S", 32, "cv", 0)
    sc["Q3"] = dict(value=r, z=abs(r["mean"]) / r["sem"], pass_=bool(abs(r["mean"]) >= 10 * r["sem"]))
    # Q4
    Ls = np.array([16, 24, 32])
    sds = []
    for L in Ls:
        k = np.concatenate([kvals(data[("P", L)], L, kind, 0, EPS) for kind in ("cv", "sh")])
        sds.append(float(k.std(ddof=1)))
    slope = float(np.polyfit(np.log(Ls), np.log(sds), 1)[0])
    sc["Q4"] = dict(L=Ls.tolist(), sd=sds, slope=slope, pass_=bool(-1.15 <= slope <= -0.85))
    res = dict(eps=EPS, summary=S, summary_eps008=S08, scores=sc)
    json.dump(res, open(os.path.join(OUT, "stage2", "EX-GC128_stage2_scores.json"), "w"), indent=1)
    for k, v in sc.items():
        print(k, {kk: vv for kk, vv in v.items() if kk not in ("values",)})
    return res


if __name__ == "__main__":
    {"stage2": score2}[sys.argv[1]]()
