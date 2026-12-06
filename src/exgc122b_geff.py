"""EX-GC122 Stage 1b: G_eff from volume-profile fluctuations, and the GR slope forecast
(EXPLORATORY; CVM, our construction). Committed before any M > 0 run.

Plan: spec/EX-GC122_stage1b_plan.md ("G_eff"). Lattice units a = 1 (spatial edge length).

1. Effective action. The 2+1 minisuperspace action for spatial area A(t) on S^2 slices:
   with ds^2 = dt^2 + a(t)^2 dOmega^2, integral sqrt(g) R = 4 pi integral (2 - 2 adot^2) dt after
   integrating by parts, so the kinetic term is adot^2 / (2G) per unit time (magnitude; the
   Euclidean conformal sign is reversed, and CDT's effective action has the positive sign, as in
   AJL/Ambjorn et al. 4D). With A = 4 pi a^2, adot^2 = Adot^2 / (16 pi A), so
        S_kin = (1 / (32 pi G)) integral dt Adot^2 / A.
   Discretised with A = c2 N2, c2 = sqrt(3)/4 (equilateral triangle) and slice spacing dt:
        S_kin = (c2 / (16 pi G dt)) sum_t (N2(t+1) - N2(t))^2 / (N2(t+1) + N2(t)).
   The lattice effective action is written (1/Gamma) sum_t (dN2)^2 / (N2 + N2'), so
        1/Gamma = c2 / (16 pi G_eff dt),   8 pi G_eff = Gamma c2 / (2 dt).
2. dt from volume matching: V3 = N3 / (6 sqrt 2) (regular tetrahedra) = dt * c2 * sum_t N2(t).
3. Gamma from fluctuations: for (y - x)^2 / (x + y), d^2/dxdy at x = y = n is -1/n. So the
   precision matrix P = C^{-1} of the aligned profile has P[t, t+1] = -(1/Gamma) * 2/(n_t + n_{t+1}).
   C is the covariance of the aligned N2 profiles over the "bulk" slices (mean >= 5% of the peak;
   excludes the stalk). The total volume is held nearly fixed (eps term, 2% N3 window), which makes
   the constant mode stiff and adds a large constant to every element of C^{-1}; so the constant
   mode over the bulk is projected out and P is the pseudo-inverse of Q C Q (as in the 4D CDT
   analyses at fixed volume). Gamma_t^{-1} = -P[t, t+1] (n_t + n_{t+1}) / 2 for pairs with both means
   >= 50% of the peak; 1/Gamma = mean over those pairs; error = jackknife over 10 blocks of samples.
   [Method note, 2026-12-06, before any Stage 1b run: a first version inverted C without the
   projection and gave 1/Gamma = -0.043 on the Stage 1a4 k0 = 4 records (wrong sign, from the
   stiff total-volume mode). With the projection the same records give a flat nearest-neighbour
   term 1/Gamma ~ 0.056 across the blob, next-nearest ~ 0, diagonal ~ 2/Gamma: the expected
   kinetic structure. The projected form is the method of record.]
   Secondary (reported, not used): the same with bulk = mean >= 20% of the peak.
4. GR forecast. A static particle of mass m costs action m * (proper time) = m * T * dt, so the
   per-slice action M of the plan is m = M / dt, and delta = 8 pi G m gives
        d delta / dM (GR) = 8 pi G_eff / dt = Gamma c2 / (2 dt^2).
   B3 compares this with the measured d<delta_2>/dM. M here is the plan's M (per slice, with the
   counted weight e^(-M sum_t n(v_t)/nbar), nbar = <n(v_t)> at M = 0).

Usage: python src/exgc122b_geff.py rec1.json [rec2.json ...]   (records with prof, N3, N0, nbar)
"""
import json
import math
import os
import sys

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from exgc122_cdt import align  # noqa: E402

C2 = math.sqrt(3) / 4
BULK, PAIR = 0.05, 0.50


def kept(r):
    nb = r["nbar"]
    return [i for i, n in enumerate(r["N3"]) if abs(n - nb) <= 0.02 * nb]


def gamma_inv(P, m, frac=BULK):
    pk = m.max()
    bulk = np.where(m >= frac * pk)[0]
    C = np.cov(P[:, bulk].T)
    n = len(bulk)
    Q = np.eye(n) - np.ones((n, n)) / n
    Pr = np.linalg.pinv(Q @ C @ Q, rcond=1e-8)
    vals = []
    for a in range(len(bulk) - 1):
        t, u = bulk[a], bulk[a + 1]
        if u == t + 1 and m[t] >= PAIR * pk and m[u] >= PAIR * pk:
            vals.append(-Pr[a, a + 1] * (m[t] + m[u]) / 2)
    return float(np.mean(vals)), vals, bulk


def geff(recs):
    P, n3 = [], []
    for r in recs:
        k = kept(r)
        P += [align(r["prof"][i]) for i in k]
        n3 += [r["N3"][i] for i in k]
    P = np.array(P, float)
    m = P.mean(0)
    gi, vals, bulk = gamma_inv(P, m)
    nb = 10
    L = len(P) // nb
    jk = []
    for b in range(nb):
        Pb = np.delete(P, slice(b * L, (b + 1) * L), axis=0)
        jk.append(gamma_inv(Pb, Pb.mean(0))[0])
    jk = np.array(jk)
    gi_err = float(math.sqrt((nb - 1) / nb * ((jk - jk.mean()) ** 2).sum()))
    gamma = 1 / gi
    N3m = float(np.mean(n3))
    V3 = N3m / (6 * math.sqrt(2))
    dt = V3 / (C2 * m.sum())
    eight_pi_G = gamma * C2 / (2 * dt)
    slope = eight_pi_G / dt
    rel = gi_err / gi
    return dict(samples=len(P), N3=N3m, sumN2=float(m.sum()), peak=float(m.max()), bulk_slices=len(bulk),
                pairs=len(vals), inv_gamma=gi, inv_gamma_err=gi_err, inv_gamma_pairs=[float(v) for v in vals],
                gamma=gamma, dt=dt, eight_pi_G_eff=eight_pi_G, G_eff=eight_pi_G / (8 * math.pi),
                gr_slope_ddelta_dM=slope, gr_slope_rel_err=rel,
                secondary_inv_gamma_bulk20=gamma_inv(P, m, 0.20)[0])


if __name__ == "__main__":
    recs = [json.load(open(f)) for f in sys.argv[1:]]
    print(json.dumps(geff(recs), indent=1))
