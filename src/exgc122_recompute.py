"""EX-GC122 Stage 1a separate recompute (EXPLORATORY; CVM, our construction).

Independent analysis path from the raw records (shared dependency: run_k*_N*.json only):
- alignment: centre of the heaviest 9-slice periodic window (not the circular mean);
- cos^2 fit: grid search over (t0, w) with the amplitude solved by linear least squares
  (no scipy curve_fit), same slice selection (> 5% of peak) and RMS definition;
- N0/N3 and the minimum-size fraction recomputed with plain loops.
Writes results/EX-GC122/recompute.json and prints a comparison with score.json.
"""
import glob
import json
import os

import numpy as np

D = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "results", "EX-GC122")


def align9(p):
    p = np.asarray(p, float)
    T = len(p)
    s = [sum(p[(c + d) % T] for d in range(-4, 5)) for c in range(T)]
    c = int(np.argmax(s))
    return np.roll(p, T // 2 - c)


def gridfit(m):
    peak = m.max()
    sel = np.where(m > 0.05 * peak)[0]
    t = sel.astype(float)
    y = m[sel]
    best = None
    c0 = float(np.argmax(m))
    for t0 in np.arange(c0 - 4, c0 + 4.001, 0.02):
        for w in np.arange(1.0, 15.0, 0.02):
            x = (t - t0) / w
            b = np.where(np.abs(x) < np.pi / 2, np.cos(x) ** 2, 0.0)
            bb = b @ b
            if bb == 0:
                continue
            A = (b @ y) / bb
            r = y - A * b
            e = r @ r
            if best is None or e < best[0]:
                best = (e, A, t0, w)
    e, A, t0, w = best
    return dict(A=float(A), t0=float(t0), w=float(w), rms=float(np.sqrt(e / len(y)) / peak))


def main():
    out = {}
    for fn in sorted(glob.glob(os.path.join(D, "run_k*_N*.json"))):
        r = json.load(open(fn))
        nb = r["nbar"]
        idx = [i for i in range(len(r["N3"])) if abs(r["N3"][i] - nb) <= 0.02 * nb]
        m = np.mean([align9(r["prof"][i]) for i in idx], 0)
        f = gridfit(m)
        ratio = sum(r["N0"][i] / r["N3"][i] for i in idx) / len(idx)
        n4 = sum(1 for i in idx for x in r["prof"][i] if x == 4)
        out[f"k{r['k0']:.1f}_N{nb}"] = dict(fit=f, N0_over_N3=ratio, minfrac=n4 / (len(idx) * r["T"]),
                                            kept=len(idx))
    json.dump(out, open(os.path.join(D, "recompute.json"), "w"), indent=1)
    S = json.load(open(os.path.join(D, "score.json")))["runs"]
    print("run        rms(score/recomp)   w(score/recomp)   A(score/recomp)   N0/N3   minfrac")
    for k, v in out.items():
        s = S[k]
        print(f"{k:12s} {s['fit']['rms']:.3f}/{v['fit']['rms']:.3f}   {s['fit']['w']:.2f}/{v['fit']['w']:.2f}"
              f"   {s['fit']['A']:.1f}/{v['fit']['A']:.1f}   {s['N0_over_N3']:.4f}/{v['N0_over_N3']:.4f}"
              f"   {s['minfrac']:.3f}/{v['minfrac']:.3f}")
    # recomputed scores (same frozen thresholds)
    lN = np.log([4000, 8000, 16000])
    ks = ["k3.0_N4000", "k3.0_N8000", "k3.0_N16000"]
    if all(k in out for k in ks):
        print("F3 recompute slopes w %.3f A %.3f" % (
            np.polyfit(lN, np.log([out[k]["fit"]["w"] for k in ks]), 1)[0],
            np.polyfit(lN, np.log([out[k]["fit"]["A"] for k in ks]), 1)[0]))


if __name__ == "__main__":
    main()
