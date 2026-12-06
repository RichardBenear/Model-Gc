"""EX-GC122 Stage 1b driver: heavy test particle on a marked worldline (EXPLORATORY; CVM, our construction).
Plan: spec/EX-GC122_stage1b_plan.md, with pre-run addendum spec/EX-GC122_stage1b_prerun.md.
Engine: exgc122b_nb (gates C1b, C2b, C2p).

Phase 1 (one job per seed): Stage 1a4 preparation at T = 64, N3 = 16,000 (seeded blob; 2000 sweeps at
k0 = 3 with k3 tuning; k0 = 4: 5000 tuning sweeps, 95000 frozen), then a worldline is placed and
the state is saved (base_<seed>.npz, not committed; SHA-256 in the ledger).
Phase 2 (one job per coupling, M, seed): load the base state, set Mc, 20000 equilibration sweeps,
50000 measurement sweeps, a sample every 10 sweeps. A sweep is N3target = 16,000 attempted moves
(all six move types). Per sample: N0, N3, X = sum_t n(v_t), the N2(t) profile and, for r = 1, 2, 3,
the t-average of A_r (spatial triangles touching the slice-graph ball of radius r-1 around v_t).
Per-slice sums of n, A_r, A_r^2 aligned on the blob centre are accumulated for secondary analysis.
C1b (check_nb, check_manifold, worldline integrity) every 5e7 moves and at the end.
In-run stop: summed busy-job time (completed + running) >= STOP_CORE_H.

Usage (PC):  set MODELG_WORKERS=8 && python src/exgc122b_run.py
Speed test:  python src/exgc122b_run.py --bench
"""
import glob
import hashlib
import json
import os
import sys
import time
from multiprocessing import Pool

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from exgc122_cdt import check_manifold, align  # noqa: E402
from exgc122b_nb import NB, build, to_py, check_nb, place_worldline  # noqa: E402

T, EPS, K0, NBAR = 64, 0.002, 4.0, 16000
PRE, TUNE, FROZEN = 2000, 5000, 95000
EQ, MEAS, EVERY, CKPT = 20000, 50000, 10, 10000
NBAR_N = 10.75     # frozen normaliser: 2<N3/N0> at k0 = 4, 16k (Stage 1a4 records); scorer rescales M to <n(v_t)>_M=0
CHECK_EVERY = 50_000_000
STOP_CORE_H = 9.5
OUT = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "results", "EX-GC122", "stage1b")
SEEDS = ("A", "B")
MS = (0.0, 0.05, 0.1, 0.2, 0.4)
JOBS = [("cnt", M, s) for M in (0.0, 0.05, 0.1, 0.2, 0.4) for s in SEEDS] + [("len", 0.4, s) for s in SEEDS]  # M = 0 first: G_eff, FDT, reference
STATE = ("tv", "tn", "tlo", "tkind", "tlist", "tpos", "tfree", "vtime", "vtet", "vlist", "vpos", "vfree", "n31", "wl")


def tune(g, nsw, advance):
    hist = []
    for _ in range(nsw // 10):
        s = []
        for _ in range(10):
            advance(NBAR)
            s.append(g.N3)
        g.k3 += 2 * EPS * (np.mean(s) - NBAR)
        hist.append(g.k3)
    return hist


def save_state(g, fn):
    d = {k: getattr(g, k) for k in STATE}
    d.update(scal=np.array([g.ntf, g.nvf, g.N3, g.N0, g.wlon], np.int64),
             fl=np.array([g.k0, g.k3, g.eps, g.nbar]))
    np.savez(fn, **d)


def load_state(fn):
    z = np.load(fn)
    g = NB(T, 4 * NBAR, NBAR)
    for k in STATE:
        getattr(g, k)[...] = z[k]
    g.ntf, g.nvf, g.N3, g.N0, g.wlon = (int(x) for x in z["scal"])
    g.k0, g.k3, g.eps, g.nbar = (float(x) for x in z["fl"])
    return g


def sha(fn):
    return hashlib.sha256(open(fn, "rb").read()).hexdigest()


class Checker:
    def __init__(self, g):
        self.g, self.moves, self.since, self.n, self.fails = g, 0, 0, 0, []

    def check(self):
        g = self.g
        self.n += 1
        b, m = check_nb(g), check_manifold(to_py(g))
        w = g.wl_ok() if g.wlon else 0
        if b or m or w:
            self.fails.append((self.moves, int(b), str(m), int(w)))

    def advance(self, n):
        self.g.run(n)
        self.moves += n
        self.since += n
        if self.since >= CHECK_EVERY:
            self.since = 0
            self.check()


def heartbeat(nm):
    with open(os.path.join(OUT, nm + ".running"), "w") as f:
        f.write(str(time.time()))


def done(nm, wall):
    hb = os.path.join(OUT, nm + ".running")
    if os.path.exists(hb):
        os.remove(hb)


def base_job(sd):
    nm = f"base_{sd}"
    fn = os.path.join(OUT, nm + ".json")
    if os.path.exists(fn):
        return nm
    heartbeat(nm)
    t0 = time.time()
    seed = 20261230 + (500 if sd == "B" else 0)
    g = build(T, 4 * NBAR, NBAR, 3.0, 1.46, EPS, NBAR, seed)
    g.grow_window(NBAR, T // 2 - 10, T // 2 + 9)
    ck = Checker(g)
    k3pre = tune(g, PRE, ck.advance)
    g.k0, g.k3 = K0, 1.63
    k3hist = tune(g, TUNE, ck.advance)
    for _ in range(FROZEN):
        ck.advance(NBAR)
    ok = place_worldline(g, np.random.default_rng(seed))
    ck.check()
    npz = os.path.join(OUT, nm + ".npz")
    save_state(g, npz)
    rec = dict(seed_label=sd, seed=seed, T=T, k0=K0, eps=EPS, nbar=NBAR, k3=g.k3, k3pre=k3pre, k3hist=k3hist,
               sweeps=dict(pre=PRE, tune=TUNE, frozen=FROZEN), moves=ck.moves, worldline_placed=bool(ok),
               N0=int(g.N0), N3=int(g.N3), c1=dict(checks=ck.n, fails=ck.fails), npz_sha256=sha(npz),
               wall_s=time.time() - t0, platform=dict(python=sys.version.split()[0], numpy=np.__version__, os=sys.platform))
    json.dump(rec, open(fn, "w"), indent=1)
    done(nm, rec["wall_s"])
    return nm


def m_job(arg):
    cp, M, sd = arg
    nm = f"run_{cp}_M{M:.2f}_{sd}"
    fn = os.path.join(OUT, nm + ".json")
    if os.path.exists(fn) and json.load(open(fn)).get("complete"):
        return nm
    heartbeat(nm)
    t0 = time.time()
    g = load_state(os.path.join(OUT, f"base_{sd}.npz"))
    seed = 20261240 + (500 if sd == "B" else 0) + int(round(M * 1000)) + (7 if cp == "len" else 0)
    from exgc122b_nb import seed as nbseed
    nbseed(seed)
    g.Mc = M / NBAR_N if cp == "cnt" else 0.0
    ck = Checker(g)
    for _ in range(EQ):
        ck.advance(NBAR)
    g.acc[:, :] = 0
    nv = np.zeros(T, np.int64)
    A = np.zeros((T, 3), np.int64)
    S = dict(N0=[], N3=[], X=[], A1=[], A2=[], A3=[], prof=[])
    acc_sl = np.zeros((7, T))   # aligned per-slice sums: n, A1, A2, A3, A1^2, A2^2, A3^2
    nal = 0

    def write(complete):
        names = ("26", "62", "23", "32", "44", "particle")
        rec = dict(coupling=cp, M=M, Mc=g.Mc, nbar_n_used=NBAR_N, seed_label=sd, seed=seed, T=T, k0=K0, eps=EPS,
                   nbar=NBAR, k3=g.k3, sweeps=dict(eq=EQ, meas=MEAS, every=EVERY, done=len(S["X"]) * EVERY),
                   moves=ck.moves, c1=dict(checks=ck.n, every=CHECK_EVERY, fails=ck.fails),
                   acc={m: dict(tried=int(g.acc[i, 0]), acc=int(g.acc[i, 1])) for i, m in enumerate(names)},
                   aligned_slice_sums=dict(n=nal, rows=["n", "A1", "A2", "A3", "A1sq", "A2sq", "A3sq"],
                                           sums=acc_sl.round(3).tolist()),
                   len_action_const=M * T if cp == "len" else None,
                   wall_s=time.time() - t0, moves_per_s=ck.moves / (time.time() - t0), complete=complete,
                   platform=dict(python=sys.version.split()[0], numpy=np.__version__, os=sys.platform), **S)
        tmp = fn + ".tmp"
        with open(tmp, "w") as f:
            json.dump(rec, f, separators=(",", ":"))
        os.replace(tmp, fn)

    for sw in range(MEAS):
        ck.advance(NBAR)
        if sw % EVERY == EVERY - 1:
            g.meas(nv, A)
            prof = [int(x) for x in g.n31]
            S["N0"].append(int(g.N0)); S["N3"].append(int(g.N3)); S["X"].append(int(nv.sum()))
            S["A1"].append(float(A[:, 0].mean())); S["A2"].append(float(A[:, 1].mean())); S["A3"].append(float(A[:, 2].mean()))
            S["prof"].append(prof)
            # aligned per-slice sums (same shift as the profile alignment)
            p = np.asarray(prof, float)
            ang = 2 * np.pi * np.arange(T) / T
            c = np.arctan2((p * np.sin(ang)).sum(), (p * np.cos(ang)).sum())
            sh = T // 2 - int(round(c / (2 * np.pi) * T)) % T
            rows = np.vstack([nv, A[:, 0], A[:, 1], A[:, 2], A[:, 0] ** 2, A[:, 1] ** 2, A[:, 2] ** 2]).astype(float)
            acc_sl += np.roll(rows, sh, axis=1)
            nal += 1
        if sw % CKPT == CKPT - 1 and sw < MEAS - 1:
            write(False)
    ck.check()
    write(True)
    done(nm, 0)
    return nm


def busy_core_h():
    s = 0.0
    for f in glob.glob(os.path.join(OUT, "base_*.json")) + glob.glob(os.path.join(OUT, "run_*.json")):
        r = json.load(open(f))
        if "wall_s" in r and r.get("complete", True):
            s += r["wall_s"]
    for f in glob.glob(os.path.join(OUT, "*.running")):
        s += time.time() - float(open(f).read())
    return s / 3600


def ledger(stopped):
    recs = {os.path.basename(f)[:-5]: json.load(open(f)) for f in glob.glob(os.path.join(OUT, "*.json"))
            if os.path.basename(f).startswith(("base_", "run_"))}
    led = dict(core_h_sum_jobs=sum(r["wall_s"] for r in recs.values()) / 3600, stopped=stopped,
               jobs={k: dict(complete=r.get("complete", True), wall_s=r["wall_s"],
                             npz_sha256=r.get("npz_sha256"), meas_sweeps=r.get("sweeps", {}).get("done")) for k, r in recs.items()},
               platform=sys.platform)
    json.dump(led, open(os.path.join(OUT, "ledger.json"), "w"), indent=1)
    return led


def run_phase(p, fn, args):
    res = p.map_async(fn, args)
    while not res.ready():
        res.wait(60)
        ch = busy_core_h()
        print(time.strftime("%H:%M"), "busy core-h %.2f" % ch, flush=True)
        if ch >= STOP_CORE_H:
            print("IN-RUN STOP", flush=True)
            p.terminate()
            return True
    return False


def bench():
    """Speed of the Phase-2 loop at 16k (cloud or PC): sweeps/s with the worldline on, Mc = 0.04."""
    g = build(T, 4 * NBAR, NBAR, 3.0, 1.46, EPS, NBAR, 1)
    g.grow_window(NBAR, T // 2 - 10, T // 2 + 9)
    g.k0, g.k3 = K0, 1.63
    g.run(20 * NBAR)
    t0 = time.time(); g.run(10 * NBAR); t_off = (time.time() - t0) / 10
    place_worldline(g, np.random.default_rng(1)); g.Mc = 0.04
    g.run(2 * NBAR)
    t0 = time.time(); g.run(10 * NBAR); t_on = (time.time() - t0) / 10
    nv = np.zeros(T, np.int64); A = np.zeros((T, 3), np.int64)
    t0 = time.time()
    for _ in range(50):
        g.meas(nv, A)
    t_meas = (time.time() - t0) / 50
    est_base = (PRE + TUNE + FROZEN) * t_off / 3600
    est_m = (EQ + MEAS) * t_on / 3600 + MEAS / EVERY * t_meas / 3600
    out = dict(s_per_sweep_off=t_off, s_per_sweep_on=t_on, s_per_meas=t_meas, est_base_h=est_base, est_mjob_h=est_m,
               est_total_h=2 * est_base + len(JOBS) * est_m, platform=sys.platform)
    print(out)
    return out


if __name__ == "__main__":
    os.makedirs(OUT, exist_ok=True)
    if "--bench" in sys.argv:
        json.dump(bench(), open(os.path.join(OUT, "bench.json"), "w"), indent=1)
        sys.exit()
    nw = int(os.environ.get("MODELG_WORKERS", "8"))
    for f in glob.glob(os.path.join(OUT, "*.running")):
        os.remove(f)   # stale heartbeats from an interrupted earlier start
    stopped = False
    with Pool(nw) as p:
        stopped = run_phase(p, base_job, list(SEEDS))
        if not stopped:
            stopped = run_phase(p, m_job, JOBS)
    print(ledger(stopped), flush=True)
