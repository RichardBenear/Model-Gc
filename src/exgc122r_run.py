"""EX-GC122 Stage 1a2 driver: re-benchmark at the published settings (EXPLORATORY; CVM, our construction).

Plan: spec/EX-GC122_stage1a2_plan.md. Engine: exgc122_nb (unchanged from Stage 1a).
Per job: seeded-blob start; 2000 sweeps at the start coupling (k0 = 3 'ext' or 8 'dec') with k3 tuning;
switch to target k0: 3000 tuning sweeps, 5000 frozen, 20000 measurement sweeps (every 10th recorded).
C1 every 1e7 moves and at the end. In-run stop at STOP_CORE_H of summed job time (done + running).

Usage (PC):  set MODELG_WORKERS=8 && python src/exgc122r_run.py
Speed test:  python src/exgc122r_run.py --bench
"""
import glob
import json
import os
import sys
import time
from multiprocessing import Pool

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from exgc122_cdt import check_manifold  # noqa: E402
from exgc122_nb import build, to_py, check_nb  # noqa: E402

T = 64
EPS = 0.002
PRE, TUNE, FROZEN, MEAS, EVERY = 2000, 3000, 5000, 20000, 10
CHECK_EVERY = 10_000_000
STOP_CORE_H = 11.5
OUT = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "results", "EX-GC122", "stage1a2")
K0START = {"ext": 3.0, "dec": 8.0}
K3GUESS = {3.0: 1.46, 5.0: 1.82, 5.5: 2.0, 6.0: 2.07, 6.25: 2.12, 6.5: 2.18, 6.75: 2.25, 7.0: 2.32, 8.0: 2.6}

SCAN = [5.0, 5.5, 6.0, 6.25, 6.5, 6.75, 7.0]
JOBS = [(5.0, 64000, "ext"), (5.0, 32000, "ext")] + \
       [(k0, 16000, st) for k0 in SCAN for st in ("ext", "dec")] + [(5.0, 8000, "ext")]


def name(k0, nbar, st):
    return f"run_k{k0:.2f}_N{nbar}_{st}"


def tune(g, nbar, nsw, advance):
    hist = []
    for _ in range(nsw // 10):
        s = []
        for _ in range(10):
            advance(nbar)
            s.append(g.N3)
        g.k3 += 2 * EPS * (np.mean(s) - nbar)
        hist.append(g.k3)
    return hist


def job(arg):
    k0, nbar, st = arg
    nm = name(k0, nbar, st)
    fn = os.path.join(OUT, nm + ".json")
    if os.path.exists(fn):
        return nm, 0.0
    hb = os.path.join(OUT, nm + ".running")
    t0 = time.time()
    with open(hb, "w") as f:
        f.write(str(t0))
    seed = 20261207 + int(k0 * 100) * 1000 + nbar // 1000 + (7 if st == "dec" else 0)
    k0s = K0START[st]
    g = build(T, 4 * nbar, nbar, k0s, K3GUESS[k0s], EPS, nbar, seed)
    h = int(round(8 * (nbar / 8000) ** (1 / 3)))
    g.grow_window(nbar, T // 2 - h, T // 2 + h - 1)
    st_ = dict(moves=0, since=0, nchk=0)
    c1 = []

    def check():
        st_["nchk"] += 1
        b = check_nb(g)
        m = check_manifold(to_py(g))
        if b or m:
            c1.append((st_["moves"], b, m))

    def advance(n):
        g.run(n)
        st_["moves"] += n
        st_["since"] += n
        if st_["since"] >= CHECK_EVERY:
            st_["since"] = 0
            check()

    k3pre = tune(g, nbar, PRE, advance)
    g.k0 = float(k0)
    g.k3 = float(K3GUESS[k0])
    k3hist = tune(g, nbar, TUNE, advance)
    for _ in range(FROZEN):
        advance(nbar)
    g.acc[:, :] = 0
    prof, n0, n3 = [], [], []
    for sw in range(MEAS):
        advance(nbar)
        if sw % EVERY == EVERY - 1:
            n0.append(int(g.N0))
            n3.append(int(g.N3))
            prof.append([int(x) for x in g.n31])
    check()
    wall = time.time() - t0
    names = ("26", "62", "23", "32", "44")
    rec = dict(k0=k0, nbar=nbar, start=st, k0_start=k0s, T=T, eps=EPS, seed=seed, window_h=h,
               k3=g.k3, k3pre=k3pre, k3hist=k3hist,
               sweeps=dict(pre=PRE, tune=TUNE, frozen=FROZEN, meas=MEAS, every=EVERY), moves=st_["moves"],
               c1=dict(checks=st_["nchk"], every=CHECK_EVERY, fails=c1),
               acc={m: dict(tried=int(g.acc[i, 0]), acc=int(g.acc[i, 1])) for i, m in enumerate(names)},
               N0=n0, N3=n3, prof=prof, wall_s=wall, moves_per_s=st_["moves"] / wall,
               platform=dict(python=sys.version.split()[0], numpy=np.__version__, os=sys.platform))
    tmp = fn + ".tmp"
    with open(tmp, "w") as f:
        json.dump(rec, f, separators=(",", ":"))
    os.replace(tmp, fn)
    os.remove(hb)
    return nm, wall


def used_core_h(done):
    s = sum(w for _, w in done)
    now = time.time()
    for hb in glob.glob(os.path.join(OUT, "*.running")):
        try:
            s += now - float(open(hb).read())
        except (OSError, ValueError):
            pass
    return s / 3600


def bench():
    """Measure moves/s at N3 = 16000 (k0 = 6) after a short thermalisation; one core."""
    g = build(T, 64000, 16000, 6.0, 2.07, EPS, 16000, 1)
    g.grow_window(16000, 24, 39)
    g.run(1000)
    g.run(2_000_000)
    t = time.time()
    g.run(10_000_000)
    r = 1e7 / (time.time() - t)
    t = time.time()
    check_manifold(to_py(g))
    c = time.time() - t
    tot = sum(nb * (PRE + TUNE + FROZEN + MEAS) for _, nb, _ in JOBS)
    print(f"moves/s {r:.0f}; check {c:.2f} s; total moves {tot:.2e}; est {tot / r / 3600:.2f} core-h", flush=True)


if __name__ == "__main__":
    os.makedirs(OUT, exist_ok=True)
    if "--bench" in sys.argv:
        bench()
        sys.exit()
    for hb in glob.glob(os.path.join(OUT, "*.running")):
        os.remove(hb)
    nw = int(os.environ.get("MODELG_WORKERS", "8"))
    t0 = time.time()
    done = []
    stopped = False
    prior = json.load(open(os.path.join(OUT, "ledger.json")))["core_h_sum_jobs"] if os.path.exists(
        os.path.join(OUT, "ledger.json")) else 0.0
    with Pool(nw, maxtasksperchild=1) as p:
        it = p.imap_unordered(job, JOBS)
        pending = len(JOBS)
        while pending:
            try:
                nm, w = it.next(timeout=30)
                done.append((nm, w))
                pending -= 1
                print(f"done {nm} {w:.0f}s  ({prior + used_core_h(done):.2f} core-h)", flush=True)
            except Exception as e:
                if type(e).__name__ != "TimeoutError":
                    raise
            if prior + used_core_h(done) >= STOP_CORE_H:
                print("IN-RUN STOP at %.2f core-h" % (prior + used_core_h(done)), flush=True)
                p.terminate()
                stopped = True
                break
    led = dict(wall_s=time.time() - t0, workers=nw, core_h_sum_jobs=prior + sum(w for _, w in done) / 3600,
               stopped=stopped, done=done, platform=sys.platform)
    with open(os.path.join(OUT, "ledger.json"), "w") as f:
        json.dump(led, f, indent=1)
    print(led, flush=True)
