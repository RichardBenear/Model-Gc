"""EX-GC133 Stage D (exploratory): extensive uniform-strain term of the PV-balanced 3D Hodge DK vacuum on Poisson
(Delaunay-in-metric) substrates vs the regular lattice's exact (Bloch) value.  Design D2: m 1.0 (+1), PV 1.3/1.6/1.9,
STr 1 = M^2 = M^4 = 0; strains 0, +-0.3 (diag, off).  Plan spec/EX-GC133D_plan.md.  CVM, our construction.
  python src/exgc133d.py gates | run [stop_h] | score
"""
import json, os, platform, sys, time
for k in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS"): os.environ[k] = "1"
from concurrent.futures import ProcessPoolExecutor
import numpy as np, scipy
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
import exgc133b as E, exgc133c as Bc
ROOT = os.path.dirname(HERE); OUT = os.path.join(ROOT, "results", "EX-GC133", "stageD"); REC = os.path.join(OUT, "records")
MS = [1.0, 1.3, 1.6, 1.9]
_A = np.vstack([np.ones(4), np.array(MS) ** 2, np.array(MS) ** 4]); C = np.r_[1.0, np.linalg.solve(_A[:, 1:], -_A[:, 0])]
EP = 0.3; CHS = ("diag", "off"); ENT = 20261209; NS = {10: 40, 12: 16}


def U_of(L, k): return E.poisson_u(L, np.random.default_rng(np.random.SeedSequence(ENT, spawn_key=(1334, L, k))))


def Wset(sub, U, L, e, ch):
    B = L * E.strain(e, ch); cx = E.complex_for(sub, U, L, B); Ms, ds, _ = E.operators(cx, B)
    W = E.W_fast(Ms, ds, MS); return [float(W[m]) for m in MS]


def job(a):
    L, k = a; t = time.process_time(); U = U_of(L, k); rec = dict(L=L, k=k, V=len(U), W0=Wset("P", U, L, 0.0, "diag"), W={})
    for ch in CHS:
        for e in (EP, -EP): rec["W"][f"{ch}|{e:+.2f}"] = Wset("P", U, L, e, ch)
    rec["cpu_s"] = time.process_time() - t; rec["meta"] = dict(python=platform.python_version(), numpy=np.__version__, scipy=scipy.__version__)
    return rec


def fname(a): return os.path.join(REC, f"P_L{a[0]}_k{a[1]:03d}.json")


def run(stop_h):
    os.makedirs(REC, exist_ok=True); todo = [(L, k) for L, n in NS.items() for k in range(n) if not os.path.exists(fname((L, k)))]
    todo.sort(key=lambda a: -a[0]); used = sum(json.load(open(os.path.join(REC, f)))["cpu_s"] for f in os.listdir(REC)) / 3600
    with ProcessPoolExecutor(int(os.environ.get("MODELG_WORKERS", 4))) as ex:
        for r in ex.map(job, todo):
            json.dump(r, open(fname((r["L"], r["k"])), "w")); used += r["cpu_s"] / 3600
            print(r["L"], r["k"], "%.0f s used %.3f" % (r["cpu_s"], used), flush=True)
            if used > stop_h: print("IN-RUN STOP", flush=True); ex.shutdown(cancel_futures=True); break
    print("done used %.3f" % used, flush=True)


def KR(L, ch):
    cx, info, types = Bc.template(); W = {e: np.array([Bc.W_bloch(Bc.bloch_parts(cx, info, types, E.strain(e, ch)), L, MS)[m] for m in MS]) for e in (-EP, 0, EP)}
    return float(C @ (W[EP] + W[-EP] - 2 * W[0])) / EP ** 2 / L ** 3


def gates():
    L = 10; out = {}
    for ch in CHS:
        U = E.grid_u(L); Ws = {e: np.array(Wset("R", U, L, e, ch)) for e in (-EP, 0, EP)}
        ks = float(C @ (Ws[EP] + Ws[-EP] - 2 * Ws[0])) / EP ** 2 / L ** 3; kb = KR(L, ch); out[f"G1|{ch}"] = abs(ks / kb - 1)
    out["KR"] = {f"{L}|{ch}": KR(L, ch) for L in (10, 12, 64) for ch in CHS}
    out["pass"] = all(out[f"G1|{ch}"] <= 1e-6 for ch in CHS); out["PV_weights"] = C.tolist()
    os.makedirs(OUT, exist_ok=True); json.dump(out, open(os.path.join(OUT, "gates.json"), "w"), indent=1); print(out)


def Kp(r, ch):
    W = {k: np.array(v) for k, v in r["W"].items()}; return float(C @ (W[f"{ch}|{EP:+.2f}"] + W[f"{ch}|{-EP:+.2f}"] - 2 * np.array(r["W0"]))) / EP ** 2 / r["L"] ** 3


def score():
    g = json.load(open(os.path.join(OUT, "gates.json"))); KRv = g["KR"]; R = {}
    for f in sorted(os.listdir(REC)):
        r = json.load(open(os.path.join(REC, f))); R.setdefault(r["L"], []).append(r)
    T, S = {}, dict(F1=True, F2=True, F3=True)
    for L in (10, 12):
        for ch in CHS:
            v = np.array([Kp(r, ch) for r in R[L]]); mu, se = v.mean(), v.std(ddof=1) / np.sqrt(len(v))
            kr, kinf = KRv[f"{L}|{ch}"], KRv[f"64|{ch}"]; tail = abs(kr - kinf)
            T[f"{L}|{ch}"] = dict(mean=mu, sem=se, sd=v.std(ddof=1), n=len(v), K_R_L=kr, K_R_inf=kinf, z_vs_R=(kr - mu) / se)
            if ch == "off": S["F1"] &= abs(mu) <= max(3 * se, 0.1 * kinf)
            else: S["F2"] &= abs(mu) <= 3 * se + tail
            if ch == "off": S["F3"] &= (kr - mu) >= 5 * se
    S["F4"] = all(0.5 <= T[f"12|{ch}"]["sd"] / T[f"10|{ch}"]["sd"] <= 0.95 for ch in CHS)
    res = dict(scores={k: "pass" if v else "FAIL" for k, v in S.items()}, table=T, KR=KRv,
               cpu_core_h=sum(r["cpu_s"] for v in R.values() for r in v) / 3600)
    json.dump(res, open(os.path.join(OUT, "EX-GC133D_results.json"), "w"), indent=1); print(json.dumps(res, indent=1))


if __name__ == "__main__":
    {"gates": gates, "run": lambda: run(float(sys.argv[2]) if len(sys.argv) > 2 else 3.6), "score": score}[sys.argv[1]]()
