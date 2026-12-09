"""EX-GC128 driver (CVM, our construction). Plan: spec/EX-GC128_plan.md (+ pre-production amendments in explore/LOG.md).

  python src/exgc128.py stage0            -> results/EX-GC128/EX-GC128_stage0.json
  python src/exgc128.py s2gate            -> results/EX-GC128/stage2/gate_G1.json
  python src/exgc128.py stage2            -> results/EX-GC128/stage2/records/*.json (resumable per batch)
  python src/exgc128.py stage1            -> results/EX-GC128/stage1/records/*.json (resumable per run)
Workers: MODELG_WORKERS (default 4). Seeds: numpy SeedSequence(entropy=20261209, spawn key per job).
"""
import json, os, platform, sys, time
from concurrent.futures import ProcessPoolExecutor

os.environ.setdefault("OMP_NUM_THREADS", "1")
os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
os.environ.setdefault("MKL_NUM_THREADS", "1")
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
ROOT = os.path.dirname(HERE)
OUT = os.path.join(ROOT, "results", "EX-GC128")
ENTROPY = 20261209
SUBCODE = {"P": 0, "S": 1, "R": 2}


def plat():
    import scipy
    return dict(python=platform.python_version(), numpy=np.__version__, scipy=scipy.__version__,
                system=platform.system(), machine=platform.machine())


# ------------------------------------------------------------------ Stage 2
S2 = dict(m=0.5, eps=(0.08, 0.12), kinds=("cv", "sh"), nq=(0, 1, 2),
          plan={"P": {16: 400, 24: 400, 32: 400}, "S": {16: 200, 24: 200, 32: 200}, "R": {16: 1, 24: 1, 32: 1}},
          batch=20, stop_core_h=0.9)


def s2_sample(sub, L, k):
    import exgc128_vac as V
    ss = np.random.SeedSequence(ENTROPY, spawn_key=(2, SUBCODE[sub], L, k))
    rng = np.random.default_rng(ss)
    X = V.points(sub, L, rng)
    cx = V.base_complex(X, L)
    W0, _ = V.W_of(cx, 0.0, 0.0, "cv", S2["m"])
    rec = dict(V=int(cx.V), W0=W0, W={}, flips={})
    for kind in S2["kinds"]:
        for j in S2["nq"]:
            q = 2 * np.pi * j / L
            for e in S2["eps"]:
                for sg in (1, -1):
                    W, nf = V.W_of(cx, sg * e, q, kind, S2["m"])
                    key = f"{kind}|{j}|{sg * e:+.2f}"
                    rec["W"][key] = W
                    rec["flips"][key] = int(nf)
    return rec


def s2_batch(args):
    sub, L, k0, k1 = args
    t = time.process_time()
    recs = [s2_sample(sub, L, k) for k in range(k0, k1)]
    return dict(sub=sub, L=L, k0=k0, k1=k1, samples=recs, cpu_s=time.process_time() - t, platform=plat())


def stage2():
    d = os.path.join(OUT, "stage2", "records")
    os.makedirs(d, exist_ok=True)
    jobs = []
    for sub in ("R", "P", "S"):
        for L, n in S2["plan"][sub].items():
            for k0 in range(0, n, S2["batch"]):
                jobs.append((sub, L, k0, min(n, k0 + S2["batch"])))
    todo = [j for j in jobs if not os.path.exists(os.path.join(d, f"{j[0]}_L{j[1]}_{j[2]:04d}.json"))]
    spent = sum(json.load(open(os.path.join(d, f)))["cpu_s"] for f in os.listdir(d)) / 3600
    print(f"stage2: {len(jobs)} batches, {len(todo)} to do, spent {spent:.3f} core-h", flush=True)
    nw = int(os.environ.get("MODELG_WORKERS", "4"))
    with ProcessPoolExecutor(nw) as ex:
        futs = {ex.submit(s2_batch, j): j for j in todo}
        for f in futs:
            r = f.result()
            j = futs[f]
            json.dump(r, open(os.path.join(d, f"{j[0]}_L{j[1]}_{j[2]:04d}.json"), "w"))
            spent += r["cpu_s"] / 3600
            print(f"done {j} cpu {r['cpu_s']:.1f}s total {spent:.3f} core-h", flush=True)
            if spent > S2["stop_core_h"]:
                print("IN-RUN STOP reached", flush=True)
                for g in futs:
                    g.cancel()
                break


def s2gate():
    """G1: log det via Hodge (D0, D2 dense) = route a1 = production route, L = 8, 5 P samples + R + S."""
    import exgc128_vac as V
    out = []
    for sub, n in (("P", 5), ("S", 1), ("R", 1)):
        for k in range(n):
            rng = np.random.default_rng(np.random.SeedSequence(ENTROPY, spawn_key=(9, SUBCODE[sub], k)))
            cx = V.base_complex(V.points(sub, 8, rng), 8)
            for (e, q, kind) in ((0.0, 0.0, "cv"), (0.12, 2 * np.pi / 8, "cv"), (0.12, 2 * np.pi / 8, "sh")):
                Ws, par = V.W_of(cx, e, q, kind, 0.5, ret_parts=True, route="schur")
                Wa, _ = V.W_of(cx, e, q, kind, 0.5, route="a1")
                c = par["cx"]
                M1 = par["M1"].toarray()
                D0 = (c.d0.T @ par["M1"] @ c.d0).toarray()
                D2 = 2.0 * c.d1.toarray() @ np.linalg.solve(M1, c.d1.T.toarray())
                l0 = np.linalg.slogdet(D0 + 0.25 * np.eye(len(D0)))[1]
                l2 = np.linalg.slogdet(D2 + 0.25 * np.eye(len(D2)))[1]
                Wh = -2.0 * (l0 + l2)
                out.append(dict(sub=sub, k=k, eps=e, kind=kind, W_schur=Ws, W_a1=Wa, W_hodge=Wh,
                                rel_a1=abs(Ws - Wa) / abs(Ws), rel_hodge=abs(Ws - Wh) / abs(Ws)))
    mx = max(max(o["rel_a1"], o["rel_hodge"]) for o in out)
    res = dict(rows=out, max_rel=mx, G1_pass=bool(mx <= 1e-10), platform=plat())
    os.makedirs(os.path.join(OUT, "stage2"), exist_ok=True)
    json.dump(res, open(os.path.join(OUT, "stage2", "gate_G1.json"), "w"), indent=1)
    print("G1 max rel", mx, "pass", res["G1_pass"])


# ------------------------------------------------------------------ Stage 0
def stage0():
    import exgc128_stage0 as S0
    os.makedirs(OUT, exist_ok=True)
    r = S0.run()
    r["platform"] = plat()
    json.dump(r, open(os.path.join(OUT, "EX-GC128_stage0.json"), "w"), indent=1)
    print("stage0 pass", r["pass"])


if __name__ == "__main__":
    {"stage0": stage0, "s2gate": s2gate, "stage2": stage2}[sys.argv[1]]()
