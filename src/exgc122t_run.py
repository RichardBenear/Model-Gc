"""EX-GC122 Stage 1a4 driver: long runs at k0 = 4 (EXPLORATORY; CVM, our construction).
Plan: spec/EX-GC122_stage1a4_plan.md. Checkpoints the record every CKPT measurement sweeps;
ledger written from the record files. No maxtasksperchild (Windows hang in 1a2).
Usage (PC): set MODELG_WORKERS=5 && python src/exgc122t_run.py
"""
import glob, json, os, sys, time
from multiprocessing import Pool
import numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from exgc122_cdt import check_manifold  # noqa: E402
from exgc122_nb import build, to_py, check_nb  # noqa: E402
import exgc122r_run as R  # noqa: E402  (tune helper, constants)

T, EPS, K0 = 64, 0.002, 4.0
PRE, TUNE, FROZEN, MEAS, EVERY, CKPT = 2000, 5000, 95000, 100000, 20, 10000
CHECK_EVERY = 50_000_000
STOP_CORE_H = 11.5
OUT = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "results", "EX-GC122", "stage1a4")
JOBS = [(32000, "A"), (16000, "A"), (16000, "B"), (8000, "A"), (8000, "B")]


def job(arg):
    nbar, sd = arg
    nm = f"run_k4.00_N{nbar}_{sd}"
    fn = os.path.join(OUT, nm + ".json")
    if os.path.exists(fn) and json.load(open(fn)).get("complete"):
        return nm
    t0 = time.time()
    seed = 20261208 + nbar // 1000 + (500 if sd == "B" else 0)
    g = build(T, 4 * nbar, nbar, 3.0, 1.46, EPS, nbar, seed)
    h = int(round(8 * (nbar / 8000) ** (1 / 3)))
    g.grow_window(nbar, T // 2 - h, T // 2 + h - 1)
    st = dict(moves=0, since=0, nchk=0)
    c1 = []

    def check():
        st["nchk"] += 1
        b = check_nb(g)
        m = check_manifold(to_py(g))
        if b or m:
            c1.append((st["moves"], b, m))

    def advance(n):
        g.run(n)
        st["moves"] += n
        st["since"] += n
        if st["since"] >= CHECK_EVERY:
            st["since"] = 0
            check()

    k3pre = R.tune(g, nbar, PRE, advance)
    g.k0, g.k3 = K0, 1.68
    k3hist = R.tune(g, nbar, TUNE, advance)
    for _ in range(FROZEN):
        advance(nbar)
    g.acc[:, :] = 0
    prof, n0, n3 = [], [], []

    def write(complete):
        names = ("26", "62", "23", "32", "44")
        rec = dict(k0=K0, nbar=nbar, start="ext", seed_label=sd, T=T, eps=EPS, seed=seed, window_h=h,
                   k3=g.k3, k3pre=k3pre, k3hist=k3hist,
                   sweeps=dict(pre=PRE, tune=TUNE, frozen=FROZEN, meas=MEAS, every=EVERY, done=len(prof) * EVERY),
                   moves=st["moves"], c1=dict(checks=st["nchk"], every=CHECK_EVERY, fails=c1),
                   acc={m: dict(tried=int(g.acc[i, 0]), acc=int(g.acc[i, 1])) for i, m in enumerate(names)},
                   N0=n0, N3=n3, prof=prof, wall_s=time.time() - t0,
                   moves_per_s=st["moves"] / (time.time() - t0), complete=complete,
                   platform=dict(python=sys.version.split()[0], numpy=np.__version__, os=sys.platform))
        tmp = fn + ".tmp"
        with open(tmp, "w") as f:
            json.dump(rec, f, separators=(",", ":"))
        os.replace(tmp, fn)

    for sw in range(MEAS):
        advance(nbar)
        if sw % EVERY == EVERY - 1:
            n0.append(int(g.N0)); n3.append(int(g.N3)); prof.append([int(x) for x in g.n31])
        if sw % CKPT == CKPT - 1 and sw < MEAS - 1:
            write(False)
    check()
    write(True)
    return nm


def ledger(stopped):
    recs = [json.load(open(f)) for f in glob.glob(os.path.join(OUT, "run_*.json"))]
    led = dict(core_h_sum_jobs=sum(r["wall_s"] for r in recs) / 3600, stopped=stopped,
               jobs={f"N{r['nbar']}_{r['seed_label']}": dict(complete=r["complete"], wall_s=r["wall_s"],
                                                             meas_sweeps=r["sweeps"]["done"]) for r in recs},
               platform=sys.platform)
    json.dump(led, open(os.path.join(OUT, "ledger.json"), "w"), indent=1)
    return led


if __name__ == "__main__":
    os.makedirs(OUT, exist_ok=True)
    nw = int(os.environ.get("MODELG_WORKERS", "5"))
    t0 = time.time()
    stopped = False
    with Pool(nw) as p:
        res = p.map_async(job, JOBS)
        while not res.ready():
            res.wait(60)
            if (time.time() - t0) * min(nw, len(JOBS)) / 3600 >= STOP_CORE_H:
                print("IN-RUN STOP", flush=True)
                p.terminate()
                stopped = True
                break
            print(time.strftime("%H:%M"), "elapsed %.2f h" % ((time.time() - t0) / 3600), flush=True)
    print(ledger(stopped), flush=True)
