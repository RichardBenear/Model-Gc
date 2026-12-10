"""EX-GC133 Stage E (exploratory): 4D Euclidean Hodge Dirac-Kahler vacuum (PV-balanced, m 1.0 + PV 1.3/1.6/1.9),
uniform off-diagonal (xy) shear +-0.3 at fixed volume, Poisson Delaunay-in-metric substrate at L 4 vs the regular
(Kuhn) lattice's exact Bloch value.  Plan spec/EX-GC133E_plan.md.  CVM, our construction.
  python src/exgc133g.py gates | run [stop_h] | score
"""
import os
for k in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS"): os.environ[k] = "1"
import json, platform, sys, time
from concurrent.futures import ProcessPoolExecutor
import numpy as np, scipy
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
import exgc133e as G, exgc133f as F
ROOT = os.path.dirname(HERE); OUT = os.path.join(ROOT, "results", "EX-GC133", "stageE"); REC = os.path.join(OUT, "records")
MS = [1.0, 1.3, 1.6, 1.9]; _A = np.vstack([np.ones(4), np.array(MS) ** 2, np.array(MS) ** 4]); C = np.r_[1.0, np.linalg.solve(_A[:, 1:], -_A[:, 0])]
EP = 0.3; L = 4; NSAMP = 48; ENT = 20261209


def U_of(k): return G.poisson_u(L, 4, np.random.default_rng(np.random.SeedSequence(ENT, spawn_key=(1335, L, k))))


def Wset(sub, U, LL, e):
    B = LL * G.strain(e, "off", 4); cx = G.complex_for(sub, U, LL, B); Ms, _ = G.whitney(cx, B); W = G.W_fast(cx, Ms, MS)
    return [float(W[m]) for m in MS], cx.n


def job(k):
    t = time.process_time(); U = U_of(k); rec = dict(L=L, k=k, V=len(U), W={})
    for e in (0.0, EP, -EP):
        W, n = Wset("P", U, L, e); rec["W"][f"{e:+.2f}"] = W; rec.setdefault("n", {})[f"{e:+.2f}"] = n
    rec["cpu_s"] = time.process_time() - t; rec["meta"] = dict(python=platform.python_version(), numpy=np.__version__, scipy=scipy.__version__)
    return rec


def run(stop_h):
    os.makedirs(REC, exist_ok=True); fn = lambda k: os.path.join(REC, f"P_L{L}_k{k:03d}.json")
    todo = [k for k in range(NSAMP) if not os.path.exists(fn(k))]
    used = sum(json.load(open(os.path.join(REC, f)))["cpu_s"] for f in os.listdir(REC)) / 3600
    with ProcessPoolExecutor(int(os.environ.get("MODELG_WORKERS", 4))) as ex:
        for r in ex.map(job, todo):
            json.dump(r, open(fn(r["k"]), "w")); used += r["cpu_s"] / 3600; print(r["k"], "%.0f s used %.3f" % (r["cpu_s"], used), flush=True)
            if used > stop_h: print("IN-RUN STOP", flush=True); ex.shutdown(cancel_futures=True); break
    print("done used %.3f" % used, flush=True)


def KR_bloch(LL):
    tp = F.template(4); W = {e: np.array([F.W_bloch(F.parts(*tp, G.strain(e, "off", 4)), LL, 4, MS)[m] for m in MS]) for e in (-EP, 0, EP)}
    return float(C @ (W[EP] + W[-EP] - 2 * W[0])) / EP ** 2 / LL ** 4


def gates():
    out = {}
    U = G.grid_u(L, 4); Wd = {e: np.array(Wset("R", U, L, e)[0]) for e in (-EP, 0, EP)}
    kd = float(C @ (Wd[EP] + Wd[-EP] - 2 * Wd[0])) / EP ** 2 / L ** 4
    with ProcessPoolExecutor(4) as ex: vals = list(ex.map(KR_bloch, (10, 8, 6, 5, 4)))
    out["KR"] = {str(LL): v for LL, v in zip((10, 8, 6, 5, 4), vals)}
    out["G1"] = abs(kd / out["KR"]["4"] - 1); out["PV_weights"] = C.tolist(); out["pass"] = out["G1"] <= 1e-6
    os.makedirs(OUT, exist_ok=True); json.dump(out, open(os.path.join(OUT, "gates.json"), "w"), indent=1); print(out)


def K_of(r):
    W = {k: np.array(v) for k, v in r["W"].items()}; return float(C @ (W[f"{EP:+.2f}"] + W[f"{-EP:+.2f}"] - 2 * W["+0.00"])) / EP ** 2 / L ** 4


def score():
    g = json.load(open(os.path.join(OUT, "gates.json"))); kr, kinf = g["KR"]["4"], g["KR"]["10"]
    v = np.array([K_of(json.load(open(os.path.join(REC, f)))) for f in sorted(os.listdir(REC))]); mu, se = v.mean(), v.std(ddof=1) / np.sqrt(len(v))
    S = dict(E1=abs(mu) <= 3 * se + abs(kr - kinf), E2=(kr - mu) >= 5 * se)
    res = dict(scores={k: "pass" if x else "FAIL" for k, x in S.items()}, mean=mu, sem=se, sd=v.std(ddof=1), n=len(v), K_R_L4=kr, K_R_inf=kinf,
               z_vs_R=(kr - mu) / se, ratio_to_R_inf=mu / kinf, values=v.tolist(),
               cpu_core_h=sum(json.load(open(os.path.join(REC, f)))["cpu_s"] for f in os.listdir(REC)) / 3600)
    json.dump(res, open(os.path.join(OUT, "EX-GC133E_results.json"), "w"), indent=1); print(json.dumps({k: x for k, x in res.items() if k != "values"}, indent=1))


if __name__ == "__main__":
    {"gates": gates, "run": lambda: run(float(sys.argv[2]) if len(sys.argv) > 2 else 1.85), "score": score}[sys.argv[1]]()
