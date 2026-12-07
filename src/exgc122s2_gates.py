"""EX-GC122 Stage 2 gates D1 and D2 (EXPLORATORY; CVM, our construction). Run before production.

D1 (operator identities) on an 8k, T = 64 configuration at k0 = 0: d1 d0 = 0, d2 d1 = 0 exactly;
   sum q_e = 6 N3, sum n_v = 4 N3; L_k symmetric (<= 1e-12); for each mass,
   1/2 sum_p ln det(m^2 + L_p) = ln det(m^2 + L1) + ln det(m^2 + L3) to <= 1e-9 relative.
D2 (delayed acceptance is exact) on a small complex (T = 8, N3 ~ 400, k0 = 0, eps 0.02, no worldline):
   chain 1 = base chain, sampled every 5 sweeps, reweighted by exp(N_f STr F);
   chain 2 = delayed-acceptance chain with the driver's da_block, blocks of 5 sweeps, continuing from
   chain 1's final state (same k3: a first version prepared chain 2 separately, with its own tuned k3,
   i.e. a different target; it failed for that reason and is not the gate of record);
   N_f chosen so the reweighting shifts <N0> visibly. Pass: |z| <= 2 for <N0>, <STr F>, <N31max>
   (batch-mean errors, 20 batches), and the reweighting shift of at least one observable >= 3 sigma
   (the gate has power).
Writes results/EX-GC122/stage2/gates.json.
"""
import json
import math
import os
import sys
import time

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import exgc122s2_run as RUN  # noqa: E402
from exgc122s2_dk import complex_from, laplacians, logdet  # noqa: E402
from exgc122b_nb import build, seed as nbseed  # noqa: E402


def d1():
    g = build(64, 32000, 8000, 3.0, 1.46, 0.002, 8000, 4711)
    g.grow_window(8000, 22, 41)
    for i in range(3000):
        g.run(8000)
        if i % 10 == 9:
            g.k3 += 0.004 * (g.N3 - 8000)
    g.k0 = 0.0
    for i in range(2000):
        g.run(8000)
        if i % 10 == 9:
            g.k3 += 0.004 * (g.N3 - 8000)
    tv = np.asarray(g.tv)[np.asarray(g.tlist)[:g.N3]]
    c = complex_from(tv)
    D = c["D"]
    L = laplacians(c)
    out = dict(n=c["n"], dd1=float(abs(D[1] @ D[0]).max()), dd2=float(abs(D[2] @ D[1]).max()),
               sum_q=int(c["qe"].sum()), six_N3=6 * c["n"][3], sum_n=int(c["nv"].sum()), four_N3=4 * c["n"][3],
               sym=max(float(abs(Lk - Lk.T).max()) for Lk in L), euler=c["n"][0] - c["n"][1] + c["n"][2] - c["n"][3])
    rel = []
    for m in RUN.MASSES:
        ld = [logdet(Lk, m * m) for Lk in L]
        a, b = 0.5 * sum(ld), ld[1] + ld[3]
        rel.append(abs(a - b) / abs(a))
    out["dk_rel"] = rel
    out["pass"] = (out["dd1"] == 0 and out["dd2"] == 0 and out["sum_q"] == out["six_N3"] and out["sum_n"] == out["four_N3"]
                   and out["sym"] <= 1e-12 and max(rel) <= 1e-9)
    return out


def small(seed):
    T, N = 8, 400
    g = build(T, 4 * N, N, 3.0, 1.46, 0.02, N, seed)
    g.grow_window(N, 1, 6)
    for i in range(4000):
        g.run(N)
        if i % 10 == 9:
            g.k3 += 2 * 0.02 * (g.N3 - N)
    g.k0 = 0.0
    for i in range(4000):
        g.run(N)
        if i % 10 == 9:
            g.k3 += 2 * 0.02 * (g.N3 - N)
    return g, N


def bm(x, nb=20):
    x = np.asarray(x, float)
    L = len(x) // nb
    b = np.array([x[j * L:(j + 1) * L].mean() for j in range(nb)])
    return float(x.mean()), float(b.std(ddof=1) / math.sqrt(nb))


def bm_w(x, w, nb=20):
    x, w = np.asarray(x, float), np.asarray(w, float)
    L = len(x) // nb
    est = (x * w).sum() / w.sum()
    jk = []
    for j in range(nb):
        m = np.ones(len(x), bool)
        m[j * L:(j + 1) * L] = False
        jk.append((x[m] * w[m]).sum() / w[m].sum())
    jk = np.array(jk)
    return float(est), float(math.sqrt((nb - 1) / nb * ((jk - jk.mean()) ** 2).sum()))


def d2(nf, nsamp, sd=91):
    out = {}
    g, N = small(sd)
    nbseed(sd + 1)
    obs = dict(N0=[], STr=[], N31max=[])
    for i in range(nsamp):
        g.run(5 * N)
        f, s = RUN.fvac(g)
        obs["N0"].append(g.N0); obs["STr"].append(s); obs["N31max"].append(int(np.max(g.n31)))
    S = np.array(obs["STr"])
    w = np.exp(nf * (S - S.mean()))
    base = {k: bm(v) for k, v in obs.items()}
    rw = {k: bm_w(v, w) for k, v in obs.items()}
    # same prepared complex and the same k3 / eps (continue from the base chain's final state)
    nbseed(sd + 3)
    rng = np.random.default_rng(sd + 4)
    f, s = RUN.fvac(g)
    da = dict(N0=[], STr=[], N31max=[])
    acc = 0
    for i in range(nsamp):
        a, s, f = RUN.da_block(g, nf, s, f, rng, g.run, 5 * N)
        acc += a
        da["N0"].append(g.N0); da["STr"].append(s); da["N31max"].append(int(np.max(g.n31)))
    dav = {k: bm(v) for k, v in da.items()}
    z = {k: (dav[k][0] - rw[k][0]) / math.hypot(dav[k][1], rw[k][1]) for k in obs}
    shift = {k: (rw[k][0] - base[k][0]) / math.hypot(rw[k][1], base[k][1]) for k in obs}
    out = dict(N_f=nf, samples=nsamp, base=base, reweighted=rw, da=dav, z=z, shift_sigma=shift, da_acceptance=acc / nsamp,
               ess_frac=float(w.sum() ** 2 / (w ** 2).sum() / len(w)), sd_STr=float(S.std()))
    out["pass"] = all(abs(v) <= 2 for v in z.values()) and max(abs(v) for v in shift.values()) >= 3
    return out


def pooled(files):
    """D2 of record (pre-run note): the three independent D2 runs pooled; z on inverse-variance
    pooled differences (DA - reweighted) and pooled reweighting shifts."""
    runs = [json.load(open(f))["D2"] for f in files]
    out = dict(files=[os.path.basename(f) for f in files], z={}, shift_sigma={})
    for k in ("N0", "STr", "N31max"):
        d = np.array([r["da"][k][0] - r["reweighted"][k][0] for r in runs])
        e = np.array([math.hypot(r["da"][k][1], r["reweighted"][k][1]) for r in runs])
        w = 1 / e ** 2
        out["z"][k] = float((d * w).sum() / w.sum() / math.sqrt(1 / w.sum()))
        sh = np.array([r["reweighted"][k][0] - r["base"][k][0] for r in runs])
        es = np.array([math.hypot(r["reweighted"][k][1], r["base"][k][1]) for r in runs])
        ws = 1 / es ** 2
        out["shift_sigma"][k] = float((sh * ws).sum() / ws.sum() / math.sqrt(1 / ws.sum()))
    out["pass"] = all(abs(v) <= 2 for v in out["z"].values()) and max(abs(v) for v in out["shift_sigma"].values()) >= 3
    return out


if __name__ == "__main__":
    if "--pool" in sys.argv:
        fs = sys.argv[sys.argv.index("--pool") + 1:]
        res = json.load(open(os.path.join(RUN.OUT, "gates.json")))
        res["D2_record"] = pooled(fs)
        res["D2"]["pass_single_run"] = res["D2"]["pass"]
        res["D2"]["pass"] = res["D2_record"]["pass"]
        json.dump(res, open(os.path.join(RUN.OUT, "gates.json"), "w"), indent=1)
        print(json.dumps(res["D2_record"], indent=1))
        sys.exit()
    if "--d2only" in sys.argv:
        nf, ns, sd, fn = float(sys.argv[2]), int(sys.argv[3]), int(sys.argv[4]), sys.argv[5]
        json.dump(dict(D2=d2(nf, ns, sd), platform=RUN.platform()), open(os.path.join(RUN.OUT, fn), "w"), indent=1)
        sys.exit()
    t0 = time.time()
    res = dict(D1=d1())
    print("D1", res["D1"], flush=True)
    nf = float(sys.argv[1]) if len(sys.argv) > 1 else 2.0
    ns = int(sys.argv[2]) if len(sys.argv) > 2 else 20000
    res["D2"] = d2(nf, ns)
    print("D2", json.dumps(res["D2"], indent=1), flush=True)
    res["wall_s"] = time.time() - t0
    res["platform"] = RUN.platform()
    os.makedirs(RUN.OUT, exist_ok=True)
    json.dump(res, open(os.path.join(RUN.OUT, "gates.json"), "w"), indent=1)
