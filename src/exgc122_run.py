"""EX-GC122 Stage 1a production driver (EXPLORATORY; CVM, our construction).

Production engine: exgc122_nb (numba). Settings frozen in spec/EX-GC122_stage1a_prerun.md.
Jobs (T = 32, eps = 0.002):
  k0 = 3.0 at Nbar = 4000, 8000, 16000            (F2, F3)
  k0 = 5.0, 5.5, 6.0, 6.5, 7.0, 7.5 at Nbar = 8000 (F1, F2 at k0 = 5, F4)
Per job: seeded-blob start (grow_window over slices T/2-h .. T/2+h-1, h = round(8 (Nbar/8000)^(1/3)));
5000 thermalisation sweeps, of which the first 2000 tune k3 (k3 <- k3 + 2 eps (<N3> - Nbar)
every 10 sweeps); then 15000 measurement sweeps, recording every 10th sweep
N2(t) (raw), N0, N3, N1t. A sweep = Nbar attempted moves.
C1: neighbour-table check plus full check_manifold every 1e7 moves and at the end.
In-run stop: stop all work once DEV_CORE_H + (elapsed wall x workers) reaches 1.9 core-h.

Usage: MODELG_WORKERS=4 python src/exgc122_run.py
"""
import json
import os
import sys
import time
from multiprocessing import Pool

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from exgc122_cdt import check_manifold  # noqa: E402
from exgc122_nb import build, to_py, check_nb  # noqa: E402

T = 32
EPS = 0.002
THERM, TUNE, MEAS, EVERY = 5000, 2000, 15000, 10
CHECK_EVERY = 10_000_000
DEV_CORE_H = 0.75          # development, pilots and gates before production (upper bound)
STOP_CORE_H = 1.9
OUT = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "results", "EX-GC122")

JOBS = [(3.0, 16000), (3.0, 8000), (3.0, 4000)] + [(k0, 8000) for k0 in (5.0, 5.5, 6.0, 6.5, 7.0, 7.5)]
K3START = {3.0: 1.46, 5.0: 2.0, 5.5: 2.1, 6.0: 2.2, 6.5: 2.3, 7.0: 2.4, 7.5: 2.45}


def job(arg):
    k0, nbar = arg
    seed = 20261206 + int(k0 * 100) * 100000 + nbar
    fn = os.path.join(OUT, f"run_k{k0:.1f}_N{nbar}.json")
    if os.path.exists(fn):
        return fn, 0.0
    t0 = time.time()
    g = build(T, 4 * nbar, nbar, k0, K3START[k0], EPS, nbar, seed)
    h = int(round(8 * (nbar / 8000) ** (1 / 3)))
    g.grow_window(nbar, T // 2 - h, T // 2 + h - 1)
    moves = 0
    since = 0
    c1 = []
    nchk = 0

    def check():
        nonlocal nchk
        nchk += 1
        b = check_nb(g)
        m = check_manifold(to_py(g))
        if b or m:
            c1.append((moves, b, m))

    def advance(n):
        nonlocal moves, since
        g.run(n)
        moves += n
        since += n
        if since >= CHECK_EVERY:
            since = 0
            check()

    k3hist = []
    for blk in range(TUNE // 10):
        s = []
        for _ in range(10):
            advance(nbar)
            s.append(g.N3)
        g.k3 += 2 * EPS * (np.mean(s) - nbar)
        k3hist.append(g.k3)
    for _ in range(THERM - TUNE):
        advance(nbar)
    g.acc[:, :] = 0
    prof, n0, n3, n1t = [], [], [], []
    for sw in range(MEAS):
        advance(nbar)
        if sw % EVERY == EVERY - 1:
            n0.append(int(g.N0))
            n3.append(int(g.N3))
            prof.append([int(x) for x in g.n31])
    check()
    wall = time.time() - t0
    names = ("26", "62", "23", "32", "44")
    rec = dict(k0=k0, nbar=nbar, T=T, eps=EPS, seed=seed, window_h=h, k3=g.k3, k3hist=k3hist,
               sweeps=dict(therm=THERM, tune=TUNE, meas=MEAS, every=EVERY), moves=moves,
               c1=dict(checks=nchk, every=CHECK_EVERY, fails=c1),
               acc={m: dict(tried=int(g.acc[i, 0]), acc=int(g.acc[i, 1])) for i, m in enumerate(names)},
               N0=n0, N3=n3, prof=prof, wall_s=wall, moves_per_s=moves / wall,
               platform=dict(python=sys.version.split()[0], numpy=np.__version__, os=sys.platform))
    tmp = fn + ".tmp"
    with open(tmp, "w") as f:
        json.dump(rec, f, separators=(",", ":"))
    os.replace(tmp, fn)
    return fn, wall


if __name__ == "__main__":
    os.makedirs(OUT, exist_ok=True)
    nw = int(os.environ.get("MODELG_WORKERS", "4"))
    t0 = time.time()
    done = []
    stopped = False
    with Pool(nw, maxtasksperchild=1) as p:
        it = p.imap_unordered(job, JOBS)
        pending = len(JOBS)
        while pending:
            try:
                fn, w = it.next(timeout=10)
                done.append((os.path.basename(fn), w))
                pending -= 1
                print(f"done {fn} {w:.0f}s", flush=True)
            except Exception as e:  # timeout
                if type(e).__name__ != "TimeoutError":
                    raise
            used = DEV_CORE_H + (time.time() - t0) * nw / 3600
            if used >= STOP_CORE_H:
                print("IN-RUN STOP at %.3f core-h" % used, flush=True)
                p.terminate()
                stopped = True
                break
    wall = time.time() - t0
    led = dict(wall_s=wall, workers=nw, core_h_upper=wall * nw / 3600,
               core_h_sum_jobs=sum(w for _, w in done) / 3600, dev_core_h=DEV_CORE_H,
               stopped=stopped, done=done)
    with open(os.path.join(OUT, "ledger.json"), "w") as f:
        json.dump(led, f, indent=1)
    print(led)
