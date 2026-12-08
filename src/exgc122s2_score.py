"""EX-GC122 Stage 2 scorer (EXPLORATORY; CVM, our construction). Frozen before the run.

Implements the forecasts of spec/EX-GC122_stage2_plan.md with the definitions of
spec/EX-GC122_stage2_prerun.md. Reads results/EX-GC122/stage2/run_*.json, calib.json, gates.json;
writes score.json.

Definitions
- Geometry samples kept: N3 within 2% of 8,000.
- Per job: means of A1, A2, A3, X/T over kept samples. Per arm and M: mean over replicas, SE =
  replica s.d. / sqrt(n). 95% intervals use Student t with (n - 1) degrees of freedom of the
  smaller group (E, F: 6 replicas -> t5 = 2.571; R: 4 -> t3 = 3.182).
- delta_r(M1) = 2 pi (1 - A_r(M1) / A_r(M0)) within each arm. M_plan = Mc1 * <X>/T at M0 of the arm.
  slope = delta_2(M1) / M_plan; error by the delta method from the SEs of A_2(M0), A_2(M1), <X>.
- 1/Gamma per arm: exgc122b_geff on the arm's M0 records; SE by leave-one-replica-out jackknife.
  GR slope (G_eff) = gr_slope_ddelta_dM of the same call.
- A1: least squares (no intercept) of dSTr on (dN3, dN0) over the UV rows; k0_ind / N_f = coefficient
  of dN0 (S_vac = -N_f STr F, so the vacuum's k0 is N_f dSTr/dN0); pass if < 0 and |.| < 0.02.
- A2: calib.json; pass if z_K <= -3 (stiffening resolved).
- A3: continuum per-flavour 1/Gamma_ind = (sqrt3/4) (-sum_s w_s |m_s|)/(12 pi) / dt_E; pass if |c_K| > 3x.
- B1: |1/Gamma_F - (1/Gamma_E - N_f c_K)| <= t5 sqrt(SE_F^2 + SE_E^2 + (N_f SE_cK)^2) + 0.15 |N_f c_K|.
- B2: r = slope_F / slope_E with delta-method SE; p = (1/Gamma_E) / (1/Gamma_F) (measured).
  "follows G" if |r - p| <= t5 SE_r and |r - 1| > t5 SE_r; "entropic" if the reverse; else unresolved.
  B2 passes (as forecast) on "follows G".
- B3: the same with R in place of F (t3).
- B4: slope_F / GR slope (G_eff of F) < 0.5 -> pass. Also reported: slope_F / slope with 1/Gamma_ind = -N_f c_K.
- B5: reweight the E-arm fermion samples (every 200 sweeps; geometry sample at the same sweep) with
  w = exp(N_f (STr F - mean)): reweighted 1/Gamma (weighted covariance, same projection) and reweighted
  delta_2(M1) (= 2 pi (1 - <A2 w>_M1 / <A2 w>_M0)) against the F arm; SEs by replica jackknife;
  pass if both |z| <= 2.
- C1: no manifold or worldline failure in any record; D1 and D2 pass (gates.json).
"""
import glob
import json
import math
import os
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import exgc122b_geff as GE  # noqa: E402
from exgc122_cdt import align  # noqa: E402

D = os.path.join(HERE, "..", "results", "EX-GC122", "stage2")
T, NBAR, MC1 = 64, 8000, 0.2 / 10.75
MASSES = (0.2, 0.5, 1.0)
TCRIT = {5: 2.571, 3: 3.182, 4: 2.776, 2: 4.303, 1: 12.706}


def load(arm, mi):
    out = []
    for f in sorted(glob.glob(os.path.join(D, f"run_{arm}_M{mi}_r*.json"))):
        r = json.load(open(f))
        if r.get("complete") and not r.get("stopped"):
            out.append(r)
        elif arm == "F" and not r.get("complete") and r.get("da", {}).get("blocks", 0) >= 400:
            out.append(r)   # deviation 2026-12-07 (before any F data were analysed): partial F records ended
                            # by the 40.9 in-run stop, >= 400 of 1000 measurement blocks, are kept
    return out


def kept(r):
    return [i for i, n in enumerate(r["geo"]["N3"]) if abs(n - NBAR) <= 0.02 * NBAR]


def jmean(r, key):
    k = kept(r)
    x = np.array(r["geo"][key], float)[k]
    return float(x.mean())


def rep(recs, key, scale=1.0):
    v = np.array([jmean(r, key) * scale for r in recs])
    return float(v.mean()), float(v.std(ddof=1) / math.sqrt(len(v))), len(v)


def georec(r):
    return dict(prof=r["geo"]["prof"], N3=r["geo"]["N3"], N0=r["geo"]["N0"], nbar=r["nbar"])


def gamma_arm(recs):
    gl = [georec(r) for r in recs]
    full = GE.geff(gl)
    lo = np.array([GE.geff(gl[:i] + gl[i + 1:])["inv_gamma"] for i in range(len(gl))])
    n = len(gl)
    se = float(math.sqrt((n - 1) / n * ((lo - lo.mean()) ** 2).sum()))
    return full, se


def arm_slope(arm):
    r0, r1 = load(arm, 0), load(arm, 1)
    if len(r0) < 2 or len(r1) < 2:
        return None
    a0, e0, n0 = rep(r0, "A2")
    a1, e1, n1 = rep(r1, "A2")
    x, ex, _ = rep(r0, "X", 1.0 / T)
    d2 = 2 * math.pi * (1 - a1 / a0)
    ed2 = 2 * math.pi * math.hypot(e1 / a0, a1 * e0 / a0 ** 2)
    mp = MC1 * x
    s = d2 / mp
    es = abs(s) * math.hypot(ed2 / d2 if d2 else 0, ex / x)
    out = dict(n=(n0, n1), A2_M0=(a0, e0), A2_M1=(a1, e1), XT=(x, ex), M_plan=mp, delta2=(d2, ed2), slope=(s, es))
    for key in ("A1", "A3"):
        b0, f0, _ = rep(r0, key)
        b1, f1, _ = rep(r1, key)
        out["delta" + key[1]] = 2 * math.pi * (1 - b1 / b0)
    return out


def ratio_test(sa, sb, p, df):
    r = sa[0] / sb[0]
    er = abs(r) * math.hypot(sa[1] / sa[0], sb[1] / sb[0])
    t = TCRIT[df]
    inp, in1 = abs(r - p) <= t * er, abs(r - 1) <= t * er
    v = "follows G" if inp and not in1 else ("entropic" if in1 and not inp else "unresolved")
    return dict(ratio=r, se=er, predicted=p, t=t, verdict=v, passed=(v == "follows G"))


def wgamma(P, w, frac=GE.BULK):
    w = w / w.sum()
    m = (P * w[:, None]).sum(0)
    pk = m.max()
    bulk = np.where(m >= frac * pk)[0]
    X = P[:, bulk] - m[bulk]
    C = (X * w[:, None]).T @ X
    n = len(bulk)
    Q = np.eye(n) - np.ones((n, n)) / n
    Pr = np.linalg.pinv(Q @ C @ Q, rcond=1e-8)
    vals = []
    for a in range(n - 1):
        t, u = bulk[a], bulk[a + 1]
        if u == t + 1 and m[t] >= GE.PAIR * pk and m[u] >= GE.PAIR * pk:
            vals.append(-Pr[a, a + 1] * (m[t] + m[u]) / 2)
    return float(np.mean(vals))


def ferm_geo(r):
    """Fermion samples with the geometry sample taken at the same sweep (E arm)."""
    ev = r["sweeps"]["every"]
    rows = []
    for sw, s, n3 in zip(r["ferm"]["sweep"], r["ferm"]["STr"], r["ferm"]["N3"]):
        j = sw // ev - 1
        if abs(n3 - NBAR) <= 0.02 * NBAR:
            rows.append((s, align(r["geo"]["prof"][j]), r["geo"]["A2"][j]))
    return rows


def b5(nf, eM0, eM1):
    g0 = [ferm_geo(r) for r in eM0]
    g1 = [ferm_geo(r) for r in eM1]
    mu = np.mean([s for g in g0 + g1 for (s, _, _) in g])

    def est(G0, G1):
        S0 = np.array([s for g in G0 for (s, _, _) in g])
        P0 = np.array([p for g in G0 for (_, p, _) in g], float)
        A0 = np.array([a for g in G0 for (_, _, a) in g])
        S1 = np.array([s for g in G1 for (s, _, _) in g])
        A1 = np.array([a for g in G1 for (_, _, a) in g])
        w0, w1 = np.exp(nf * (S0 - mu)), np.exp(nf * (S1 - mu))
        gi = wgamma(P0, w0)
        a0, a1 = (A0 * w0).sum() / w0.sum(), (A1 * w1).sum() / w1.sum()
        return gi, 2 * math.pi * (1 - a1 / a0), float(w0.sum() ** 2 / (w0 ** 2).sum() / len(w0))

    full = est(g0, g1)
    n = min(len(g0), len(g1))
    lo = np.array([est(g0[:i] + g0[i + 1:], g1[:i] + g1[i + 1:])[:2] for i in range(n)])
    se = np.sqrt((n - 1) / n * ((lo - lo.mean(0)) ** 2).sum(0))
    return dict(inv_gamma=full[0], inv_gamma_se=float(se[0]), delta2=full[1], delta2_se=float(se[1]), ess_frac_M0=full[2])


def main():
    S = {}
    calib = json.load(open(os.path.join(D, "calib.json")))
    gates = json.load(open(os.path.join(D, "gates.json")))
    w = np.array(calib.get("weights", [1.0, -1.28, 0.28]))
    # A1
    uv = json.load(open(os.path.join(D, "run_UV.json")))
    X = np.array([[r["dN3"], r["dN0"]] for r in uv["rows"]], float)
    y = np.array([r["dSTr"] for r in uv["rows"]])
    c, *_ = np.linalg.lstsq(X, y, rcond=None)
    rng = np.random.default_rng(1)
    bs = [np.linalg.lstsq(X[i], y[i], rcond=None)[0][1] for i in (rng.integers(0, len(y), len(y)) for _ in range(1000))]
    k0f = float(c[1])
    S["A1"] = dict(k0_ind_per_flavour=k0f, se=float(np.std(bs)), rows=len(y), passed=bool(k0f < 0 and abs(k0f) < 0.02))
    # A2, A3
    S["A2"] = dict(c_K=calib["c_K"], se=calib["c_K_se"], z=calib["z_K"], passed=bool(calib["z_K"] is not None and calib["z_K"] <= -3))
    ws = np.array(calib.get("weights") or [1.0, -1.28, 0.28])
    cont = (math.sqrt(3) / 4) * (-(ws * np.array(MASSES)).sum()) / (12 * math.pi) / calib["dt_E"]
    S["A3"] = dict(continuum_per_flavour=cont, ratio=abs(calib["c_K"]) / cont, passed=bool(abs(calib["c_K"]) > 3 * cont))
    # arms
    E0, F0, R0 = load("E", 0), load("F", 0), load("R", 0)
    gE, seE = gamma_arm(E0)
    S["gamma"] = dict(E=dict(inv_gamma=gE["inv_gamma"], se=seE, dt=gE["dt"], gr_slope=gE["gr_slope_ddelta_dM"]))
    sl = {a: arm_slope(a) for a in ("E", "R", "F")}
    S["slopes"] = sl
    if len(R0) >= 2:
        gR, seR = gamma_arm(R0)
        S["gamma"]["R"] = dict(inv_gamma=gR["inv_gamma"], se=seR, dt=gR["dt"], gr_slope=gR["gr_slope_ddelta_dM"])
        if sl["R"] and sl["E"]:
            S["B3"] = ratio_test(sl["R"]["slope"], sl["E"]["slope"], gE["inv_gamma"] / gR["inv_gamma"], 3)
    nf = calib.get("N_f")
    if calib.get("phase2") and len(F0) >= 2:
        gF, seF = gamma_arm(F0)
        S["gamma"]["F"] = dict(inv_gamma=gF["inv_gamma"], se=seF, dt=gF["dt"], gr_slope=gF["gr_slope_ddelta_dM"])
        pred = calib["inv_gamma_E"] - nf * calib["c_K"]
        tol = 2.571 * math.sqrt(seF ** 2 + seE ** 2 + (nf * calib["c_K_se"]) ** 2) + 0.15 * abs(nf * calib["c_K"])
        S["B1"] = dict(measured=gF["inv_gamma"], predicted=pred, diff=gF["inv_gamma"] - pred, tol=tol,
                       passed=bool(abs(gF["inv_gamma"] - pred) <= tol))
        if sl["F"] and sl["E"]:
            S["B2"] = ratio_test(sl["F"]["slope"], sl["E"]["slope"], gE["inv_gamma"] / gF["inv_gamma"], 5)
            gi_ind = -nf * calib["c_K"]
            slope_ind = (1 / gi_ind) * (math.sqrt(3) / 4) / (2 * gF["dt"] ** 2) if gi_ind > 0 else None
            S["B4"] = dict(ratio_to_GR_Geff=sl["F"]["slope"][0] / gF["gr_slope_ddelta_dM"],
                           ratio_to_GR_Gind=(sl["F"]["slope"][0] / slope_ind) if slope_ind else None,
                           passed=bool(sl["F"]["slope"][0] / gF["gr_slope_ddelta_dM"] < 0.5))
            rw = b5(nf, E0, load("E", 1))
            zg = (rw["inv_gamma"] - gF["inv_gamma"]) / math.hypot(rw["inv_gamma_se"], seF)
            zd = (rw["delta2"] - sl["F"]["delta2"][0]) / math.hypot(rw["delta2_se"], sl["F"]["delta2"][1])
            S["B5"] = dict(reweighted=rw, z_inv_gamma=zg, z_delta2=zd, passed=bool(abs(zg) <= 2 and abs(zd) <= 2))
    fails = []
    for f in glob.glob(os.path.join(D, "run_*.json")):
        r = json.load(open(f))
        if r.get("c1", {}).get("fails"):
            fails.append(os.path.basename(f))
    S["C1"] = dict(record_failures=fails, D1=gates["D1"]["pass"], D2=gates["D2"]["pass"],
                   passed=bool(not fails and gates["D1"]["pass"] and gates["D2"]["pass"]))
    json.dump(S, open(os.path.join(D, "score.json"), "w"), indent=1, default=float)
    print(json.dumps({k: v.get("passed") if isinstance(v, dict) else None for k, v in S.items()}, indent=1))


if __name__ == "__main__":
    main()
