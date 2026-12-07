"""EX-GC122 Stage 2 driver: the counted fermion vacuum as the only gravity on 2+1 CDT
(EXPLORATORY; CVM, our construction). Plan: spec/EX-GC122_stage2_plan.md; pre-run note
spec/EX-GC122_stage2_prerun.md. Engine: exgc122b_nb (Stage 1b, gates C1/C2 passed);
fermion vacuum: exgc122s2_dk (counted Dirac-Kahler, Hodge stars from cell counts).

Jobs (each one independent: its own base state, its own seeds; nothing shared):
  E_M{0,1}_r{0..5}  k0 = 0, vacuum off;       M index 0: Mc = 0, 1: Mc = 0.2/10.75
  R_M{0,1}_r{0..3}  k0 = 4 (Regge), vacuum off
  UV                k0 = 0: 300 accepted single moves, exact Delta STr F (move-level k0_ind)
  F_M{0,1}_r{0..5}  k0 = 0 + N_f counted flavours (Phase 2), delayed acceptance with B = 50 sweeps
Base preparation (every job): seeded blob, PRE sweeps at k0 = 3 with k3 tuning, TUNE sweeps at the
arm's k0 with k3 tuning, FROZEN sweeps at fixed k3, then a worldline is placed.
E and R jobs: EQ equilibration + MEAS measurement sweeps, geometry sample every EVERY sweeps,
fermion sample (F at the 3 masses, K, N0, N3) every FEVERY sweeps.
F jobs: EQ + MEAS sweeps of the composite chain (blocks of B sweeps), sample at every block end.
Calibration (after all E_M0 records are complete, before any F job): exgc122s2_calib.calibrate.
Scheduler: one subprocess per job (no multiprocessing Pool: Stage 1a2 hang, Stage 1b lost results),
at most MODELG_WORKERS at a time. In-run stop: summed busy-job time (finished records + running
heartbeats) >= STOP_CORE_H; running jobs are terminated and remaining jobs not started.

Usage (PC):   set MODELG_WORKERS=8 && python src/exgc122s2_run.py
One job:      python src/exgc122s2_run.py --job E_M0_r0
Gate D2:      python src/exgc122s2_gates.py
"""
import glob
import json
import math
import os
import subprocess
import sys
import time
import zlib

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
os.environ.setdefault("OMP_NUM_THREADS", "1")
os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
os.environ.setdefault("MKL_NUM_THREADS", "1")

T, NBAR, EPS = 64, 8000, 0.002
PRE, TUNE, FROZEN = 2000, 5000, 13000
EQ, MEAS, EVERY, FEVERY = 10000, 50000, 20, 200
B = 50
MC1 = 0.2 / 10.75
MASSES = (0.2, 0.5, 1.0)
CHECK_EVERY = 50_000_000
STOP_CORE_H = 69.9   # PI raised cap to ~75 (decision card 21:03 UTC 2026-12-07) minus 5.1 core-h lost in the interrupted first Phase 2 launch (earlier: 38, 46, 40.9)
UV_MOVES = 300
OUT = os.path.join(HERE, "..", "results", "EX-GC122", "stage2")
STATE = ("tv", "tn", "tlo", "tkind", "tlist", "tpos", "tfree", "vtime", "vtet", "vlist", "vpos", "vfree", "n31", "wl")
SCAL = ("ntf", "nvf", "N3", "N0", "wlon")
if os.environ.get("EXGC122S2_SMOKE"):     # tiny schedule for testing the scheduler only (not used in the run)
    PRE, TUNE, FROZEN, EQ, MEAS, FEVERY, B, UV_MOVES = 200, 200, 100, 100, 400, 100, 10, 3
    OUT = os.environ["EXGC122S2_SMOKE"]


def weights(ms=MASSES):
    m, M1, M2 = ms
    a, b = np.linalg.solve([[1.0, 1.0], [M1 ** 2, M2 ** 2]], [-1.0, -m ** 2])
    return np.array([1.0, a, b])


W = weights()


def job_list():
    E = [f"E_M{i}_r{r}" for i in (0, 1) for r in range(6)]
    R = [f"R_M{i}_r{r}" for i in (0, 1) for r in range(4)]
    Fj = [f"F_M{i}_r{r}" for i in (0, 1) for r in range(6)]
    return E, R, Fj


def seed_of(name):
    return 20261300 + zlib.crc32(name.encode()) % 100000


def kterm(prof):
    p = np.asarray(prof, float)
    pp = np.roll(p, -1)
    pk = p.max()
    msk = (p >= 0.05 * pk) & (pp >= 0.05 * pk)
    return float(((pp - p) ** 2 / (p + pp))[msk].sum())


def fvac(g):
    """F(m) = ln det(m^2 + L1) + ln det(m^2 + L3) at the three masses, and STr F."""
    from exgc122s2_dk import complex_from, laplacians, logdet
    tv = np.asarray(g.tv)[np.asarray(g.tlist)[:g.N3]]
    c = complex_from(tv)
    L = laplacians(c)
    f = [logdet(L[1], m * m) + logdet(L[3], m * m) for m in MASSES]
    return f, float(np.dot(W, f))


class Checker:
    def __init__(self, g):
        self.g, self.moves, self.since, self.n, self.fails = g, 0, 0, 0, []

    def check(self):
        from exgc122_cdt import check_manifold
        from exgc122b_nb import to_py, check_nb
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


def tune(g, nsw, ck):
    for _ in range(nsw // 10):
        s = 0.0
        for _ in range(10):
            ck.advance(NBAR)
            s += g.N3
        g.k3 += 2 * EPS * (s / 10 - NBAR)


def prep(name, k0):
    from exgc122b_nb import build, place_worldline, seed as nbseed
    sd = seed_of(name)
    g = build(T, 4 * NBAR, NBAR, 3.0, 1.46, EPS, NBAR, sd)
    g.grow_window(NBAR, T // 2 - 10, T // 2 + 9)
    ck = Checker(g)
    tune(g, PRE, ck)
    g.k0 = k0
    tune(g, TUNE, ck)
    for _ in range(FROZEN):
        ck.advance(NBAR)
    ok = place_worldline(g, np.random.default_rng(sd))
    ck.check()
    nbseed(sd + 1)
    return g, ck, sd, bool(ok)


def snapshot(g):
    return {k: np.array(getattr(g, k)) for k in STATE}, [getattr(g, k) for k in SCAL]


def restore(g, snap):
    arrs, sc = snap
    for k in STATE:
        getattr(g, k)[...] = arrs[k]
    for k, v in zip(SCAL, sc):
        setattr(g, k, v)


def da_block(g, nf, s_old, f_old, rng, advance, nsteps):
    """One delayed-acceptance block: nsteps base moves (a reversible kernel to the k0 / k3 / eps /
    particle weight), then accept the whole block with min(1, exp(nf * (STr F_new - STr F_old))).
    Returns (accepted, STr F, F)."""
    snap = snapshot(g)
    advance(nsteps)
    fnew, s_new = fvac(g)
    la = nf * (s_new - s_old)
    if la >= 0 or rng.random() < math.exp(la):
        return True, s_new, fnew
    restore(g, snap)
    return False, s_old, f_old


def heartbeat(name):
    with open(os.path.join(OUT, name + ".running"), "w") as f:
        f.write(str(time.time()))


def platform():
    import scipy
    return dict(python=sys.version.split()[0], numpy=np.__version__, scipy=scipy.__version__, os=sys.platform)


def write(fn, rec):
    tmp = fn + ".tmp"
    with open(tmp, "w") as f:
        json.dump(rec, f, separators=(",", ":"))
    os.replace(tmp, fn)


def geo_sample(g, S, nv, A):
    g.meas(nv, A)
    S["N0"].append(int(g.N0)); S["N3"].append(int(g.N3)); S["X"].append(int(nv.sum()))
    S["A1"].append(float(A[:, 0].mean())); S["A2"].append(float(A[:, 1].mean())); S["A3"].append(float(A[:, 2].mean()))
    S["prof"].append([int(x) for x in g.n31])


def run_job(name):
    fn = os.path.join(OUT, f"run_{name}.json")
    if os.path.exists(fn) and json.load(open(fn)).get("complete"):
        return
    t0 = time.time()
    if name == "UV":
        return uv_job(fn, t0)
    arm, mi, rep = name.split("_")
    k0 = 4.0 if arm == "R" else 0.0
    Mc = MC1 if mi == "M1" else 0.0
    nf = 0.0
    if arm == "F":
        nf = json.load(open(os.path.join(OUT, "calib.json")))["N_f"]
    g, ck, sd, ok = prep(name, k0)
    g.Mc = Mc
    rng = np.random.default_rng(sd + 2)
    nv = np.zeros(T, np.int64)
    A = np.zeros((T, 3), np.int64)
    S = dict(N0=[], N3=[], X=[], A1=[], A2=[], A3=[], prof=[])
    FS = dict(sweep=[], N0=[], N3=[], K=[], F=[], STr=[])
    da = dict(blocks_eq=0, acc_eq=0, blocks=0, acc=0)
    rec = dict(job=name, arm=arm, k0=k0, Mc=Mc, N_f=nf, masses=list(MASSES), weights=W.tolist(), seed=sd,
               worldline_placed=ok, T=T, nbar=NBAR, eps=EPS, B=B if arm == "F" else None,
               sweeps=dict(pre=PRE, tune=TUNE, frozen=FROZEN, eq=EQ, meas=MEAS,
                           every=EVERY if arm != "F" else B, fevery=FEVERY if arm != "F" else B))

    def dump(complete, stopped=None):
        names = ("26", "62", "23", "32", "44", "particle")
        rec.update(k3=g.k3, moves=ck.moves, c1=dict(checks=ck.n, fails=ck.fails), da=da,
                   acc={m: dict(tried=int(g.acc[i, 0]), acc=int(g.acc[i, 1])) for i, m in enumerate(names)},
                   wall_s=time.time() - t0, complete=complete, stopped=stopped, platform=platform(), geo=S, ferm=FS)
        write(fn, rec)

    if arm in ("E", "R"):
        for _ in range(EQ):
            ck.advance(NBAR)
        g.acc[:, :] = 0
        for sw in range(MEAS):
            ck.advance(NBAR)
            if sw % EVERY == EVERY - 1:
                geo_sample(g, S, nv, A)
            if sw % FEVERY == FEVERY - 1:
                f, s = fvac(g)
                FS["sweep"].append(sw + 1); FS["N0"].append(int(g.N0)); FS["N3"].append(int(g.N3))
                FS["K"].append(kterm(g.n31)); FS["F"].append(f); FS["STr"].append(s)
            if sw % 10000 == 9999 and sw < MEAS - 1:
                dump(False)
    else:   # F arm: delayed acceptance
        f, s_old = fvac(g)
        nblk = (EQ + MEAS) // B
        for k in range(nblk):
            meas = k >= EQ // B
            acc, s_old, f = da_block(g, nf, s_old, f, rng, ck.advance, B * NBAR)
            key = ("blocks", "acc") if meas else ("blocks_eq", "acc_eq")
            da[key[0]] += 1
            da[key[1]] += int(acc)
            if k == EQ // B - 1:
                g.acc[:, :] = 0
                if da["acc_eq"] / max(da["blocks_eq"], 1) < 0.15:
                    ck.check()
                    dump(True, stopped="low_acceptance")
                    return
            if meas:
                geo_sample(g, S, nv, A)
                FS["sweep"].append((k + 1 - EQ // B) * B); FS["N0"].append(int(g.N0)); FS["N3"].append(int(g.N3))
                FS["K"].append(kterm(g.n31)); FS["F"].append(f); FS["STr"].append(s_old)
            if k % 200 == 199:
                dump(False)
    ck.check()
    dump(True)


def uv_job(fn, t0):
    g, ck, sd, ok = prep("UV", 0.0)
    rec = dict(job="UV", k0=0.0, masses=list(MASSES), weights=W.tolist(), seed=sd, moves_wanted=UV_MOVES, rows=[])
    f0, s0 = fvac(g)
    while len(rec["rows"]) < UV_MOVES:
        ck.advance(2000)
        n0, n3 = g.N0, g.N3
        fb, sb = fvac(g)
        a0 = np.array(g.acc[:, 1])
        while True:
            g.step()
            d = np.array(g.acc[:, 1]) - a0
            if d.sum() > 0:
                break
        ck.moves += 1
        if int(np.argmax(d)) == 5:      # particle move: no geometry change
            continue
        fa, sa = fvac(g)
        rec["rows"].append(dict(mt=int(np.argmax(d)), dN0=int(g.N0 - n0), dN3=int(g.N3 - n3),
                                dF=[a - b for a, b in zip(fa, fb)], dSTr=sa - sb))
    ck.check()
    rec.update(c1=dict(checks=ck.n, fails=ck.fails), wall_s=time.time() - t0, complete=True, platform=platform())
    write(fn, rec)


# ---------------- scheduler ----------------
def busy_core_h():
    s = 0.0
    for f in glob.glob(os.path.join(OUT, "run_*.json")):
        try:
            r = json.load(open(f))
        except Exception:
            continue
        hb = os.path.join(OUT, os.path.basename(f)[4:-5] + ".running")
        if r.get("complete") or not os.path.exists(hb):
            s += r.get("wall_s", 0.0)
    for f in glob.glob(os.path.join(OUT, "*.running")):
        try:
            s += time.time() - float(open(f).read())
        except Exception:
            pass
    return s / 3600


PARTIAL_MIN_BLOCKS = 400   # deviation 2026-12-07: F jobs ended by the 40.9 in-run stop with >= 400 measurement
                           # blocks are kept as partial records (not rerun); see the result note


def complete(name):
    fn = os.path.join(OUT, f"run_{name}.json")
    try:
        r = json.load(open(fn))
    except Exception:
        return False
    if r.get("complete", False):
        return True
    return name.startswith("F_") and r.get("da", {}).get("blocks", 0) >= PARTIAL_MIN_BLOCKS


def ledger(stopped, calib_done):
    recs = {}
    for f in glob.glob(os.path.join(OUT, "run_*.json")):
        r = json.load(open(f))
        recs[os.path.basename(f)[4:-5]] = dict(complete=r.get("complete"), wall_s=r.get("wall_s"), stopped=r.get("stopped"))
    led = dict(core_h_sum_jobs=sum(v["wall_s"] or 0 for v in recs.values()) / 3600, stop_core_h=STOP_CORE_H,
               in_run_stop=stopped, calibration_done=calib_done, jobs=recs, platform=platform())
    json.dump(led, open(os.path.join(OUT, "ledger.json"), "w"), indent=1)
    return led


def gate_ok():
    """Phase 2 also needs gate D2 (delayed acceptance exact) passed, read from gates.json."""
    try:
        return bool(json.load(open(os.path.join(OUT, "gates.json")))["D2"]["pass"])
    except Exception:
        return False


def main():
    os.makedirs(OUT, exist_ok=True)
    nw = int(os.environ.get("MODELG_WORKERS", "8"))
    for f in glob.glob(os.path.join(OUT, "*.running")):
        os.remove(f)
    E, R, Fj = job_list()
    queue = [j for j in E if j.startswith("E_M0")] + ["UV"] + [j for j in E if j.startswith("E_M1")] + R
    queue = [j for j in queue if not complete(j)]
    calib_done = os.path.exists(os.path.join(OUT, "calib.json"))
    phase2_ok = None
    if calib_done:
        phase2_ok = json.load(open(os.path.join(OUT, "calib.json")))["phase2"] and gate_ok()
        if phase2_ok:
            queue = [j for j in Fj if not complete(j)] + queue
    running = {}
    log = open(os.path.join(OUT, "run.log"), "a")
    stopped = False
    last = 0
    while queue or running:
        for j, (p, t1) in list(running.items()):
            if p.poll() is not None:
                del running[j]
                hb = os.path.join(OUT, j + ".running")
                if os.path.exists(hb):
                    os.remove(hb)
                print(time.strftime("%H:%M:%S"), "finished", j, "rc", p.returncode, "complete", complete(j), file=log, flush=True)
        if not calib_done and all(complete(j) for j in E if j.startswith("E_M0")):
            from exgc122s2_calib import calibrate
            c = calibrate(OUT)
            calib_done, phase2_ok = True, c["phase2"] and gate_ok()
            print(time.strftime("%H:%M:%S"), "calibration", json.dumps(c), "gate D2 ok:", gate_ok(), file=log, flush=True)
            if phase2_ok:
                queue = Fj + queue
        ch = busy_core_h()
        if ch >= STOP_CORE_H:
            stopped = True
            print(time.strftime("%H:%M:%S"), "IN-RUN STOP at busy core-h %.2f" % ch, file=log, flush=True)
            for j, (p, t1) in running.items():
                p.terminate()
            queue = []
            running = {}
            break
        while queue and len(running) < nw:
            j = queue.pop(0)
            if j.startswith("F_") and not phase2_ok:
                continue
            heartbeat(j)
            p = subprocess.Popen([sys.executable, os.path.abspath(__file__), "--job", j],
                                 stdout=open(os.path.join(OUT, f"{j}.out"), "w"), stderr=subprocess.STDOUT)
            running[j] = (p, time.time())
            print(time.strftime("%H:%M:%S"), "started", j, file=log, flush=True)
        if time.time() - last > 600:
            last = time.time()
            print(time.strftime("%H:%M:%S"), "busy core-h %.2f, running %d, queued %d" % (ch, len(running), len(queue)), file=log, flush=True)
            print(time.strftime("%H:%M:%S"), "busy core-h %.2f, running %s" % (ch, sorted(running)), flush=True)
        time.sleep(20)
    print(json.dumps(ledger(stopped, calib_done))[:400], flush=True)


if __name__ == "__main__":
    if "--job" in sys.argv:
        os.makedirs(OUT, exist_ok=True)
        run_job(sys.argv[sys.argv.index("--job") + 1])
    else:
        main()
