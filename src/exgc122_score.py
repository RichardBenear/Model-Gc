"""EX-GC122 Stage 1a scorer (EXPLORATORY; CVM, our construction).

Implements the scoring rules frozen in spec/EX-GC122_stage1a_prerun.md (section "Scoring").
Reads results/EX-GC122/run_k*_N*.json and gates_nb.json; writes results/EX-GC122/score.json.
"""
import glob
import json
import math
import os
import sys

import numpy as np
from scipy.optimize import curve_fit

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from exgc122_cdt import align  # noqa: E402

D = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "results", "EX-GC122")


def load():
    R = {}
    for fn in glob.glob(os.path.join(D, "run_k*_N*.json")):
        r = json.load(open(fn))
        R[(r["k0"], r["nbar"])] = r
    return R


def kept(r):
    nb = r["nbar"]
    return [i for i, n3 in enumerate(r["N3"]) if abs(n3 - nb) <= 0.02 * nb]


def mean_profile(r, idx=None):
    k = kept(r) if idx is None else idx
    P = np.array([align(r["prof"][i]) for i in k], float)
    return P.mean(0)


def cos2(t, A, t0, w):
    x = (t - t0) / w
    return A * np.cos(x) ** 2 * (np.abs(x) < np.pi / 2)


def fit(m):
    peak = m.max()
    sel = np.where(m > 0.05 * peak)[0]
    t = sel.astype(float)
    y = m[sel]
    if len(sel) < 4:
        # Fewer slices than 3 parameters + 1: no cos^2 fit possible (post-run fix, disclosed
        # in the note: the scorer crashed here). Counted as "not cos^2" (RMS = inf).
        return dict(A=float(peak), t0=float(np.argmax(m)), w=float("nan"), rms=float("inf"),
                    peak=float(peak), nsel=int(len(sel)))
    p0 = (peak, float(np.argmax(m)), max(len(sel), 2) / np.pi)
    p, _ = curve_fit(cos2, t, y, p0=p0, maxfev=20000)
    res = y - cos2(t, *p)
    rms = float(np.sqrt(np.mean(res ** 2)) / peak)
    return dict(A=float(p[0]), t0=float(p[1]), w=float(abs(p[2])), rms=rms, peak=float(peak),
                nsel=int(len(sel)))


def minfrac(r):
    k = kept(r)
    P = np.array([r["prof"][i] for i in k])
    return float((P == 4).mean())


def tau_int(x):
    x = np.asarray(x, float) - np.mean(x)
    n = len(x)
    if x.var() == 0:
        return 0.5
    c = np.correlate(x, x, "full")[n - 1:] / (x.var() * np.arange(n, 0, -1))
    tau = 0.5
    for W in range(1, n // 2):
        tau += c[W]
        if W >= 6 * tau:
            break
    return float(tau)


def decoupled(f, mf):
    return f["rms"] > 0.15 or mf > 0.5


def main():
    R = load()
    out = dict(runs={})
    for key, r in sorted(R.items()):
        k = kept(r)
        f = fit(mean_profile(r))
        half = len(k) // 2
        f1 = fit(mean_profile(r, k[:half]))
        f2 = fit(mean_profile(r, k[half:]))
        ratio = np.array(r["N0"], float) / np.array(r["N3"], float)
        out["runs"][f"k{key[0]:.1f}_N{key[1]}"] = dict(
            k0=key[0], nbar=key[1], kept=len(k), samples=len(r["N3"]), fit=f,
            fit_first_half=f1, fit_second_half=f2, minfrac=minfrac(r),
            N0_over_N3=float(ratio[k].mean()), tau_N0_samples=tau_int(np.array(r["N0"])),
            k3=r["k3"], mean_profile=mean_profile(r).round(2).tolist(),
            acc={m: v["acc"] / max(v["tried"], 1) for m, v in r["acc"].items()},
            c1_fails=r["c1"]["fails"], c1_checks=r["c1"]["checks"], wall_s=r["wall_s"])
    runs = out["runs"]
    sc = {}
    # F2
    f2 = {k: runs[k]["fit"]["rms"] for k in ("k3.0_N8000", "k5.0_N8000") if k in runs}
    sc["F2"] = dict(rms=f2, passed=len(f2) == 2 and all(v < 0.05 for v in f2.values()))
    # F3
    ks = [k for k in ("k3.0_N4000", "k3.0_N8000", "k3.0_N16000") if k in runs]
    if len(ks) == 3:
        lN = np.log([runs[k]["nbar"] for k in ks])
        sw = float(np.polyfit(lN, np.log([runs[k]["fit"]["w"] for k in ks]), 1)[0])
        sa = float(np.polyfit(lN, np.log([runs[k]["fit"]["A"] for k in ks]), 1)[0])
        sc["F3"] = dict(w_slope=sw, A_slope=sa, passed=bool(0.28 <= sw <= 0.38 and 0.60 <= sa <= 0.74))
    # F4
    if "k7.5_N8000" in runs:
        r = runs["k7.5_N8000"]
        sc["F4"] = dict(rms=r["fit"]["rms"], minfrac=r["minfrac"],
                        passed=bool(decoupled(r["fit"], r["minfrac"])))
    # F1
    scan = [5.0, 5.5, 6.0, 6.5, 7.0, 7.5]
    if all(f"k{k:.1f}_N8000" in runs for k in scan):
        rr = [runs[f"k{k:.1f}_N8000"]["N0_over_N3"] for k in scan]
        jumps = np.diff(rr)
        i = int(np.argmax(jumps))
        k0c = (scan[i] + scan[i + 1]) / 2
        lo = runs[f"k{scan[i]:.1f}_N8000"]
        hi = runs[f"k{scan[i + 1]:.1f}_N8000"]
        lo_ext = lo["fit"]["rms"] <= 0.15 and not decoupled(lo["fit"], lo["minfrac"])
        hi_dec = decoupled(hi["fit"], hi["minfrac"])
        sc["F1"] = dict(N0_over_N3=dict(zip(map(str, scan), rr)), jumps=jumps.tolist(), k0c=k0c,
                        below_extended=bool(lo_ext), above_decoupled=bool(hi_dec),
                        passed=bool(5.5 <= k0c <= 7.0 and lo_ext and hi_dec))
    # gates
    g = os.path.join(D, "gates_nb.json")
    c1ok = all(not r["c1_fails"] for r in runs.values())
    if os.path.exists(g):
        G = json.load(open(g))
        c2ok = all(G["c2"][k]["passed"] for k in ("26/62", "23/32", "flux"))
        c1ok = c1ok and not G["c1_chain_final_fails"]
    else:
        c2ok = None
    sc["C1"] = dict(passed=bool(c1ok))
    sc["C2"] = dict(passed=c2ok)
    out["scores"] = sc
    with open(os.path.join(D, "score.json"), "w") as f:
        json.dump(out, f, indent=1)
    for k, v in sc.items():
        print(k, {a: b for a, b in v.items() if a != "N0_over_N3"})


if __name__ == "__main__":
    main()
