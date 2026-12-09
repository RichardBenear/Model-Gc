"""EX-GC133 Stage B (exploratory): uniform traceless strain of a 3D (2+1D Euclidean) torus carrying a PV-balanced
Hodge Dirac-Kahler vacuum, on a regular labelled substrate (R, Freudenthal, fixed connectivity) and on random
intrinsic substrates (P, Poisson, Delaunay in the strained metric).  Plan: spec/EX-GC133B_plan.md.  CVM, our construction.
  python src/exgc133b_run.py gates | run [stop_h] | score
"""
import json, os, platform, sys, time
for k in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS"): os.environ[k] = "1"
from concurrent.futures import ProcessPoolExecutor
import numpy as np, scipy
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
import exgc133b as E
ROOT = os.path.dirname(HERE); OUT = os.path.join(ROOT, "results", "EX-GC133", "stageB"); REC = os.path.join(OUT, "records")
MS = [0.5, 0.8, 1.1, 1.4]
_A = np.vstack([np.ones(4), np.array(MS) ** 2, np.array(MS) ** 4])
C = np.r_[1.0, np.linalg.solve(_A[:, 1:], -_A[:, 0])]           # STr 1 = M^2 = M^4 = 0
EPS = (-0.2, -0.1, -0.05, 0.05, 0.1, 0.2); CHS = ("diag", "off"); ENT = 20261209
NS = {("R", 8): 1, ("R", 10): 1, ("P", 8): 40, ("P", 10): 16}


def U_of(sub, L, k):
    if sub == "R": return E.grid_u(L)
    return E.poisson_u(L, np.random.default_rng(np.random.SeedSequence(ENT, spawn_key=(1332, L, k))))


def tetkeys(cx):
    return {(tuple(sorted(t))) + tuple(np.round(np.sort(p, 0).ravel(), 6)) for t, p in zip(cx.T.tolist(), cx.Pu)}


def job(a):
    sub, L, k = a; t0 = time.process_time(); U = U_of(sub, L, k)
    def Wset(e, ch):
        B = L * E.strain(e, ch); cx = E.complex_for(sub, U, L, B); Ms, ds, av = E.operators(cx, B)
        W = E.W_fast(Ms, ds, MS); return [float(W[m]) for m in MS], cx
    W0, cx0 = Wset(0.0, "diag"); k0 = tetkeys(cx0) if sub == "P" else None
    rec = dict(sub=sub, L=L, k=k, V=len(U), T0=cx0.Tn, W0=W0, W={}, flips={})
    for ch in CHS:
        for e in EPS:
            W, cx = Wset(e, ch); key = f"{ch}|{e:+.2f}"; rec["W"][key] = W
            rec["flips"][key] = 0 if sub == "R" else len(tetkeys(cx) ^ k0)
    rec["cpu_s"] = time.process_time() - t0
    rec["meta"] = dict(python=platform.python_version(), numpy=np.__version__, scipy=scipy.__version__, system=platform.system())
    return rec


def fname(a): return os.path.join(REC, f"{a[0]}_L{a[1]}_k{a[2]:03d}.json")


def run(stop_h):
    os.makedirs(REC, exist_ok=True)
    todo = [(s, L, k) for (s, L), n in NS.items() for k in range(n)]
    todo = [a for a in todo if not os.path.exists(fname(a))]; todo.sort(key=lambda a: -a[1])
    used = sum(json.load(open(os.path.join(REC, f)))["cpu_s"] for f in os.listdir(REC)) / 3600
    print("todo", len(todo), "used %.3f" % used, flush=True)
    with ProcessPoolExecutor(int(os.environ.get("MODELG_WORKERS", 4))) as ex:
        for r in ex.map(job, todo):
            json.dump(r, open(fname((r["sub"], r["L"], r["k"])), "w")); used += r["cpu_s"] / 3600
            print(r["sub"], r["L"], r["k"], "%.0f s" % r["cpu_s"], "used %.3f" % used, flush=True)
            if used > stop_h: print("IN-RUN STOP", flush=True); ex.shutdown(cancel_futures=True); break
    print("done used %.3f" % used, flush=True)


def gates():
    out = {}
    L = 5; U = E.poisson_u(L, np.random.default_rng(np.random.SeedSequence(ENT, spawn_key=(1332, 0, 0)))); B = L * E.strain(0.1, "off")
    cx = E.complex_for("P", U, L, B); Ms, ds, av = E.operators(cx, B)
    a, b = E.W_many(Ms, ds, [0.5, 1.4]), E.W_fast(Ms, ds, [0.5, 1.4]); out["G1"] = max(abs(a[m] / b[m] - 1) for m in a)
    zm = []
    for sub, LL in (("R", 3), ("P", 4)):
        UU = E.grid_u(LL) if sub == "R" else E.poisson_u(LL, np.random.default_rng(7)); BB = LL * E.strain(0.1, "diag")
        c2 = E.complex_for(sub, UU, LL, BB); M2, d2, _ = E.operators(c2, BB)
        H = E.H_of(M2, d2, 0.0).toarray(); Ma = scipy.sparse.block_diag(M2).toarray(); Lc = np.linalg.cholesky(Ma)
        ev = np.linalg.eigvalsh(np.linalg.solve(Lc, np.linalg.solve(Lc, H).T)); zm.append(int(np.sum(np.abs(ev) < 1e-8)))
    out["G2_zero_modes"] = zm
    U2 = np.mod(U + np.array([0.31, 0.12, 0.77]), 1.0); c3 = E.complex_for("P", U2, L, B); M3, d3, _ = E.operators(c3, B)
    b2 = E.W_fast(M3, d3, [0.5, 1.4]); out["G3"] = max(abs(b2[m] / b[m] - 1) for m in b)
    out["PV_weights"] = C.tolist()
    out["pass"] = bool(out["G1"] <= 1e-9 and zm == [8, 8] and out["G3"] <= 1e-9)
    os.makedirs(OUT, exist_ok=True); json.dump(out, open(os.path.join(OUT, "gates.json"), "w"), indent=1); print(out)


# ------------------------------------------------------------------ scoring (frozen in spec/EX-GC133B_plan.md)
def load():
    R = {}
    for f in sorted(os.listdir(REC)):
        r = json.load(open(os.path.join(REC, f))); R.setdefault((r["sub"], r["L"]), []).append(r)
    return R


def dW(r, ch, e, w):
    """(W(e) - W(0)) / V for weight vector w over flavours."""
    return float(np.dot(w, np.array(r["W"][f"{ch}|{e:+.2f}"]) - np.array(r["W0"]))) / r["L"] ** 3


def curv(y):
    """LS fit y(e) = a e + b e^2 + c e^3 over the six strains; returns K = 2b."""
    e = np.array(EPS); A = np.stack([e, e ** 2, e ** 3], 1); return 2 * float(np.linalg.lstsq(A, np.array(y), rcond=None)[0][1])


def score():
    R = load(); S, rep = {}, {}
    one = np.eye(4)
    KR = {(L, ch): curv([dW(R[("R", L)][0], ch, e, C) for e in EPS]) for L in (8, 10) for ch in CHS}
    rep["K_R_PV"] = {f"L{L}|{ch}": v for (L, ch), v in KR.items()}
    rep["K_R_single"] = {f"L{L}|{ch}|m{m}": curv([dW(R[("R", L)][0], ch, e, one[i]) for e in EPS]) for L in (8, 10) for ch in CHS for i, m in enumerate(MS)}
    S["B1"] = all(abs(KR[(L, "diag")]) >= 0.005 and abs(KR[(L, "diag")]) >= 2 * abs(KR[(L, "off")]) for L in (8, 10))
    b2, b3, sdpv = True, True, {}
    for L in (8, 10):
        rs = R[("P", L)]; n = len(rs)
        for ch in CHS:
            Ks = np.array([curv([dW(r, ch, e, C) for e in EPS]) for r in rs])
            mu, se = Ks.mean(), Ks.std(ddof=1) / np.sqrt(n)
            rep[f"K_P_PV|L{L}|{ch}"] = dict(mean=float(mu), sem=float(se), sd=float(Ks.std(ddof=1)), n=n)
            b2 &= abs(mu) <= 3 * se
            pv = np.array([dW(r, ch, 0.1, C) for r in rs]); s5 = np.array([dW(r, ch, 0.1, one[0]) for r in rs])
            s14 = np.array([dW(r, ch, 0.1, one[3]) for r in rs])
            ratio = pv.std(ddof=1) / s5.std(ddof=1); b3 &= ratio <= 1e-3
            sdpv[(L, ch)] = pv.std(ddof=1)
            rep[f"rough|L{L}|{ch}"] = dict(sd_PV=float(pv.std(ddof=1)), sd_m05=float(s5.std(ddof=1)), ratio=float(ratio),
                                         m14_over_m05=float(s14.std(ddof=1) / s5.std(ddof=1)),
                                         sd_PV_by_eps={f"{e:+.2f}": float(np.std([dW(r, ch, e, C) for r in rs], ddof=1)) for e in EPS},
                                         mean_flips={f"{e:+.2f}": float(np.mean([r["flips"][f"{ch}|{e:+.2f}"] for r in rs])) for e in EPS})
    S["B2"] = bool(b2); S["B3"] = bool(b3)
    vs = {ch: sdpv[(10, ch)] / sdpv[(8, ch)] for ch in CHS}; rep["B4_ratio_L10_L8"] = vs
    S["B4"] = all(0.50 <= v <= 0.93 for v in vs.values())
    m = [rep[f"rough|L{L}|{ch}"]["m14_over_m05"] for L in (8, 10) for ch in CHS]
    S["B5"] = all(0.97 <= v <= 1.05 for v in m)
    rep["cpu_core_h"] = sum(r["cpu_s"] for v in R.values() for r in v) / 3600
    res = dict(scores={k: "pass" if v else "FAIL" for k, v in S.items()}, report=rep, PV_weights=C.tolist())
    json.dump(res, open(os.path.join(OUT, "EX-GC133B_results.json"), "w"), indent=1)
    print(json.dumps(res, indent=1))


if __name__ == "__main__":
    {"gates": gates, "run": lambda: run(float(sys.argv[2]) if len(sys.argv) > 2 else 1.9), "score": score}[sys.argv[1]]()
