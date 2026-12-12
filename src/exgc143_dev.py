"""EX-GC143 development survey (not scored; dev seeds 143700000+). Sets forecast ranges and timings."""
import os, sys, json, time
os.environ.setdefault("OMP_NUM_THREADS", "1")
import numpy as np
from multiprocessing import Pool
sys.path.insert(0, os.path.dirname(__file__)); import exgc143 as P
OUT = os.path.join(os.path.dirname(__file__), "..", "results", "EX-GC143", "dev")
DIRS = {3: {"100": [1, 0, 0], "111": [1, 1, 1]}, 4: {"1000": [1, 0, 0, 0], "1111": [1, 1, 1, 1]}}


def job(a):
    sub, L, d, seed, ks = a; t = time.time(); b = P.build(sub, L, d, seed); rec = dict(sub=sub, L=L, d=d, seed=seed, rows=[])
    for name, n in DIRS[d].items():
        n = np.array(n, float); n /= np.linalg.norm(n)
        for kk in ks:
            lam, info = P.lam_fast(b, kk * n)
            rec["rows"].append(dict(dir=name, k=kk, r=((lam / kk ** 2 - 1) / kk ** 2).tolist(), **info))
    rec["sec"] = time.time() - t
    json.dump(rec, open(os.path.join(OUT, f"{sub}{d}_L{L}_s{seed}.json"), "w")); return rec


if __name__ == "__main__":
    jobs = [("R", 3, 3, None, (0.05, 0.1, 0.2)), ("R", 3, 4, None, (0.05, 0.1, 0.2))]
    jobs += [("P", 6, 3, 143700000 + i, (0.05, 0.1, 0.2)) for i in range(8)]
    jobs += [("P", 8, 3, 143700100 + i, (0.05, 0.1, 0.2)) for i in range(6)]
    jobs += [("P", 4, 4, 143700200 + i, (0.1,)) for i in range(4)]
    with Pool(int(os.environ.get("MODELG_WORKERS", 4))) as p:
        for r in p.imap_unordered(job, jobs):
            print(r["sub"], r["d"], r["L"], r["seed"], "%.0fs" % r["sec"], [(x["dir"], x["k"], [round(v, 5) for v in x["r"]]) for x in r["rows"]], flush=True)
