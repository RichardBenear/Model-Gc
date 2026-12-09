"""EX-GC133 Stage D recompute: median and 10% trimmed mean with bootstrap SE (2000 resamples, fixed seed), F1-F3
re-evaluated; per-flavour sums re-done from raw records.  CVM, our construction."""
import json, os, sys
import numpy as np
from scipy.stats import trim_mean
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
import exgc133d as D


def main():
    g = json.load(open(os.path.join(D.OUT, "gates.json"))); R = {}
    for f in sorted(os.listdir(D.REC)):
        r = json.load(open(os.path.join(D.REC, f))); R.setdefault(r["L"], []).append(r)
    rng = np.random.default_rng(133); out, S = {}, dict(F1=True, F2=True, F3=True)
    for L in (10, 12):
        for ch in D.CHS:
            v = []
            for r in R[L]:
                s = 0.0
                for i, c in enumerate(D.C):
                    s += c * (r["W"][f"{ch}|+0.30"][i] + r["W"][f"{ch}|-0.30"][i] - 2 * r["W0"][i])
                v.append(s / 0.09 / L ** 3)
            v = np.array(v); tm = trim_mean(v, 0.1); bs = np.std([trim_mean(rng.choice(v, len(v)), 0.1) for _ in range(2000)])
            kr, kinf = g["KR"][f"{L}|{ch}"], g["KR"][f"64|{ch}"]
            out[f"{L}|{ch}"] = dict(median=float(np.median(v)), trimmed=float(tm), boot_se=float(bs))
            if ch == "off": S["F1"] &= abs(tm) <= max(3 * bs, 0.1 * kinf); S["F3"] &= (kr - tm) >= 5 * bs
            else: S["F2"] &= abs(tm) <= 3 * bs + abs(kr - kinf)
    sc = json.load(open(os.path.join(D.OUT, "EX-GC133D_results.json")))["scores"]
    res = dict(scores=S, match={k: (sc[k] == "pass") == v for k, v in S.items()}, table=out)
    json.dump(res, open(os.path.join(D.OUT, "EX-GC133D_recompute.json"), "w"), indent=1, default=bool); print(json.dumps(res, indent=1, default=bool))


if __name__ == "__main__":
    main()
