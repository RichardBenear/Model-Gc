"""EX-GC122 Stage 2 calibration (EXPLORATORY; CVM, our construction). Frozen before the run.

Runs in the driver once all six E_M0 records are complete, before any F job.
1. Regression of STr F on (N3, N0, K, 1) over all fermion samples of the E_M0 records (pooled);
   K = sum over bulk slice pairs (both N2 >= 5% of the peak) of (dN2)^2/(N2 + N2').
   Error: leave-one-replica-out jackknife over the 6 replicas.
2. 1/Gamma_E: exgc122b_geff (Stage 1b method, fixed-volume mode projected) on the E_M0 records,
   error: replica jackknife.
3. A2 resolved if |c_K / SE| >= 3. Phase 2 runs only if resolved.
4. N_f = 0.5 (1/Gamma_E) / |c_K|, rounded to 0.25 (minimum 0.25); if N_f * sd(STr F) > 1.2,
   N_f = floor(1.2 / sd / 0.25) * 0.25 (minimum 0.25). sd = pooled s.d. of STr F over the samples.
   Predicted 1/Gamma_F = 1/Gamma_E - N_f c_K.
Writes calib.json.
"""
import glob
import json
import math
import os
import sys

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))


def geo_rec(r):
    g = r["geo"]
    return dict(prof=g["prof"], N3=g["N3"], N0=g["N0"], nbar=r["nbar"])


def reg(rows):
    X = np.array([[n3, n0, k, 1.0] for (n3, n0, k, s) in rows])
    y = np.array([s for (*_, s) in rows])
    c, *_ = np.linalg.lstsq(X, y, rcond=None)
    return c


def jack(groups, fn):
    full = fn(sum(groups, []))
    n = len(groups)
    lo = np.array([fn(sum(groups[:i] + groups[i + 1:], [])) for i in range(n)])
    se = np.sqrt((n - 1) / n * ((lo - lo.mean(0)) ** 2).sum(0))
    return full, se


def calibrate(out):
    import exgc122b_geff as GE
    recs = [json.load(open(f)) for f in sorted(glob.glob(os.path.join(out, "run_E_M0_r*.json")))]
    groups = [[(a, b, k, s) for a, b, k, s in zip(r["ferm"]["N3"], r["ferm"]["N0"], r["ferm"]["K"], r["ferm"]["STr"])]
              for r in recs]
    c, se = jack(groups, reg)
    cK, seK = float(c[2]), float(se[2])
    gi_full = GE.geff([geo_rec(r) for r in recs])
    gl = [geo_rec(r) for r in recs]
    lo = np.array([GE.geff(gl[:i] + gl[i + 1:])["inv_gamma"] for i in range(len(gl))])
    gi_se = float(math.sqrt((len(gl) - 1) / len(gl) * ((lo - lo.mean()) ** 2).sum()))
    gi = gi_full["inv_gamma"]
    allS = np.array([s for g in groups for (*_, s) in g])
    sd = float(allS.std(ddof=1))
    resolved = abs(cK / seK) >= 3 if seK > 0 else False
    nf = None
    if resolved:
        nf = max(0.25, round(0.5 * gi / abs(cK) / 0.25) * 0.25)
        if nf * sd > 1.2:
            nf = max(0.25, math.floor(1.2 / sd / 0.25) * 0.25)
    from exgc122s2_run import W, MASSES
    out_d = dict(weights=W.tolist(), masses=list(MASSES), c=[float(x) for x in c], se=[float(x) for x in se], c_K=cK, c_K_se=seK, z_K=cK / seK if seK else None,
                 sign="stiffening" if cK < 0 else "loosening", resolved=bool(resolved),
                 inv_gamma_E=gi, inv_gamma_E_se=gi_se, dt_E=gi_full["dt"], geff_E=gi_full,
                 sd_STr=sd, samples=int(len(allS)), replicas=len(recs),
                 N_f=nf, predicted_inv_gamma_F=(gi - nf * cK) if nf else None, phase2=bool(resolved))
    json.dump(out_d, open(os.path.join(out, "calib.json"), "w"), indent=1)
    return out_d


if __name__ == "__main__":
    print(json.dumps(calibrate(sys.argv[1]), indent=1))
