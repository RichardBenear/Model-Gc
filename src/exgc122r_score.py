"""EX-GC122 Stage 1a2 scorer (EXPLORATORY; CVM, our construction).

Implements the frozen forecasts of spec/EX-GC122_stage1a2_plan.md. Reads
results/EX-GC122/stage1a2/run_*.json; writes results/EX-GC122/stage1a2/score.json.
Profile, alignment and cos^2 fit are those of Stage 1a (exgc122_score.fit, exgc122_cdt.align).
"""
import glob
import json
import os
import sys

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from exgc122_cdt import align  # noqa: E402
from exgc122_score import fit, tau_int  # noqa: E402

D = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "results", "EX-GC122", "stage1a2")
SCAN = [5.0, 5.5, 6.0, 6.25, 6.5, 6.75, 7.0]


def kept(r):
    nb = r["nbar"]
    return [i for i, n in enumerate(r["N3"]) if abs(n - nb) <= 0.02 * nb]


def summarise(r):
    k = kept(r)
    tau = np.array([1 - 2 * sum(r["prof"][i]) / r["N3"][i] for i in k])
    P = np.array([align(r["prof"][i]) for i in k], float)
    m = P.mean(0)
    h = len(k) // 2
    f = fit(m)
    f1 = fit(P[:h].mean(0))
    f2 = fit(P[h:].mean(0))
    nb = len(tau) // 10
    berr = float(np.std([tau[j * nb:(j + 1) * nb].mean() for j in range(10)]) / np.sqrt(10)) if nb else None
    return dict(k0=r["k0"], nbar=r["nbar"], start=r["start"], kept=len(k), tau=float(tau.mean()), tau_err=berr,
                tau_int_samples=tau_int(tau), fit=f, fit_h1=f1, fit_h2=f2,
                stalk=int((m < 0.05 * m.max()).sum()), mean_profile=m.round(2).tolist(),
                N0_over_N3=float(np.mean([r["N0"][i] / r["N3"][i] for i in k])), k3=r["k3"],
                c1_fails=r["c1"]["fails"], c1_checks=r["c1"]["checks"], wall_s=r["wall_s"],
                moves_per_s=r["moves_per_s"])


def crossing(ks, ts, level=0.10):
    for i in range(len(ks) - 1):
        if ts[i] >= level > ts[i + 1]:
            return ks[i] + (ts[i] - level) / (ts[i] - ts[i + 1]) * (ks[i + 1] - ks[i])
    return None


def stationary(s):
    a, b = s["fit_h1"]["w"], s["fit_h2"]["w"]
    return bool(np.isfinite(a) and np.isfinite(b) and abs(a - b) / ((a + b) / 2) <= 0.10)


def main():
    R = {}
    for fn in glob.glob(os.path.join(D, "run_*.json")):
        r = json.load(open(fn))
        R[(r["k0"], r["nbar"], r["start"])] = summarise(r)
    out = dict(runs={f"k{k[0]:.2f}_N{k[1]}_{k[2]}": v for k, v in sorted(R.items())})
    sc = {}
    cr = {}
    taus = {}
    for st in ("ext", "dec"):
        if all((k, 16000, st) in R for k in SCAN):
            ts = [R[(k, 16000, st)]["tau"] for k in SCAN]
            taus[st] = ts
            cr[st] = crossing(SCAN, ts)
    if len(cr) == 2:
        sc["H1"] = dict(crossing=cr, passed=all(c is not None and 6.2 <= c <= 7.0 for c in cr.values()))
        diff = [abs(a - b) for a, b in zip(taus["ext"], taus["dec"])]
        order = cr["ext"] is not None and cr["dec"] is not None and cr["ext"] >= cr["dec"]
        sc["H2"] = dict(tau_ext=taus["ext"], tau_dec=taus["dec"], max_diff=max(diff),
                        passed=bool(order and max(diff) > 0.05))
    s16 = R.get((5.0, 16000, "ext"))
    if s16:
        sc["S_16k"] = stationary(s16)
        sc["H3"] = dict(rms=s16["fit"]["rms"], stalk=s16["stalk"], stationary=sc["S_16k"],
                        passed=bool(s16["fit"]["rms"] < 0.05 and s16["stalk"] >= 10) if sc["S_16k"] else None)
    vols = [8000, 16000, 32000, 64000]
    if all((5.0, n, "ext") in R for n in vols):
        ss = [R[(5.0, n, "ext")] for n in vols]
        st_ok = [stationary(s) for s in ss]
        lN = np.log(vols)
        sw = float(np.polyfit(lN, np.log([s["fit"]["w"] for s in ss]), 1)[0])
        sa = float(np.polyfit(lN, np.log([s["fit"]["A"] for s in ss]), 1)[0])
        ok = 0.29 <= sw <= 0.39 and 0.59 <= sa <= 0.73
        sc["H4"] = dict(w_slope=sw, A_slope=sa, stationary=dict(zip(map(str, vols), st_ok)),
                        passed=bool(ok) if all(st_ok) else None)
    if (7.0, 16000, "ext") in R and (7.0, 16000, "dec") in R:
        t = [R[(7.0, 16000, s)]["tau"] for s in ("ext", "dec")]
        sc["H5"] = dict(tau=t, passed=bool(max(t) < 0.03))
    sc["C1"] = dict(passed=bool(all(not v["c1_fails"] for v in R.values())), runs=len(R))
    out["scores"] = sc
    with open(os.path.join(D, "score.json"), "w") as f:
        json.dump(out, f, indent=1)
    for k, v in sc.items():
        print(k, v)


if __name__ == "__main__":
    main()
