"""EX-GC133 Stage A (exploratory): cost of a pure relabelling on labelled vs random substrates, 1+1D Euclidean
Dirac-Kahler vacuum (GC128 engine, mass 0.5). Plan: spec/EX-GC133_plan.md (forecasts frozen 4bd01a3).
Substrates: R (regular, labelled connectivity), Pfix (X = phi^-1(Y), Y flat Poisson; connectivity frozen from X's
coordinates), Pmid (same X, Delaunay in the pull-back metric, midpoint lengths = GC128), Pexact (exact distances:
triangle shapes = phi of the unwrapped coordinates, then Delaunay). CVM, our construction.
  python src/exgc133.py gates | run [stop_h] | score
"""
import json, os, platform, sys, time
for k in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS"): os.environ[k] = "1"
from concurrent.futures import ProcessPoolExecutor
import numpy as np, scipy, scipy.sparse as sp
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
import exgc128_vac as V, exgc128_geom as Gm
ROOT = os.path.dirname(HERE); OUT = os.path.join(ROOT, "results", "EX-GC133"); REC = os.path.join(OUT, "records")
M = 0.5; EPS = (0.06, 0.12); ENT = 20261209; SUBC = dict(R=0, Pfix=1, Pmid=2, Pexact=3)
NS = dict(R=1, Pfix=20, Pmid=20, Pexact=10)
CH = {"shift_t(x)": (0, (0, 1)), "x(t)": (1, (1, 0)), "long_x(x)": (1, (0, 1)), "long_t(t)": (0, (1, 0)), "diag_t": (0, (1, 1))}


def combos():
    C = [(32, ch, n) for ch in CH for n in ((1, 2) if ch == "diag_t" else (1, 2, 4))]
    C += [(16, ch, 1) for ch in CH] + [(48, ch, 1) for ch in CH] + [(48, "long_x(x)", 3)]
    return C


def phi(eps, L, ch, n):
    d, nv = CH[ch]; qv = 2 * np.pi * n * np.array(nv, float) / L; qq = np.linalg.norm(qv); ed = np.eye(2)[d]
    xi = lambda Y: (eps / qq) * np.sin(Y @ qv)[..., None] * ed
    def g(Y):
        c = (eps / qq) * np.cos(Y @ qv); J = np.eye(2)[None] + c[:, None, None] * np.outer(ed, qv)[None]
        return np.einsum("nki,nkj->nij", J, J)
    return xi, g, qq


FLAT = lambda Y: np.broadcast_to(np.eye(2), (len(Y), 2, 2)).copy()


def inv(Y, xi, L):
    X = Y.copy()
    for _ in range(80): X = Y - xi(X)
    return X, float(np.abs(X + xi(X) - Y).max())


def Wcx(cx):
    """W = -2 log det(Delta_1 + m^2) with flat metric on the complex's own (unwrapped) coordinates (GC128 schur route)."""
    Kg, M1, A = V.operators(cx, FLAT); d1 = cx.d1; F = d1.shape[0]
    Z = sp.bmat([[M1, np.sqrt(2.0) * d1.T], [np.sqrt(2.0) * d1, -M * M * sp.identity(F)]])
    return -2.0 * (V.logdet_abs(Kg + M * M * sp.identity(cx.V)) + V.logdet_abs(Z, "COLAMD", False) - V.logdet_abs(M1))


def Wg(cx, g):
    Kg, M1, A = V.operators(cx, g); d1 = cx.d1; F = d1.shape[0]
    Z = sp.bmat([[M1, np.sqrt(2.0) * d1.T], [np.sqrt(2.0) * d1, -M * M * sp.identity(F)]])
    return -2.0 * (V.logdet_abs(Kg + M * M * sp.identity(cx.V)) + V.logdet_abs(Z, "COLAMD", False) - V.logdet_abs(M1))


def W_sub(sub, Y, L, eps, ch, n):
    """Returns W, flips, inverse-map residual."""
    if eps == 0:
        cx = V.base_complex(Y, L); return Wcx(cx), 0, 0.0
    xi, g, qq = phi(eps, L, ch, n)
    if sub == "R":
        cx = V.base_complex(Y, L); return Wg(cx, g), 0, 0.0
    X, res = inv(Y, xi, L); X = np.mod(X, L); cx = V.base_complex(X, L)
    if sub == "Pfix": return Wg(cx, g), 0, res
    if sub == "Pmid":
        cx2, nf = Gm.flip_to_delaunay(cx, g); return Wg(cx2, g), nf, res
    # Pexact: triangle shapes are phi of the unwrapped coordinates (exact distances), then Delaunay (flat)
    P2 = cx.P + xi(cx.P); Yc = np.mod(X + xi(X), L)
    cx2 = Gm.Complex(Yc, cx.T, P2, box=L); cx3, nf = Gm.flip_to_delaunay(cx2, FLAT); return Wcx(cx3), nf, res


def points(sub, L, k):
    rng = np.random.default_rng(np.random.SeedSequence(ENT, spawn_key=(133, SUBC[sub], L, k)))
    return V.points("R" if sub == "R" else "P", L, rng)


def job(args):
    sub, L, k = args; t = time.process_time(); Y = points(sub, L, k); rec = dict(sub=sub, L=L, k=k, V=len(Y), W0=None, W={}, flips={}, invres=0.0)
    rec["W0"] = W_sub(sub, Y, L, 0, None, None)[0]
    for (LL, ch, n) in combos():
        if LL != L: continue
        for e in EPS:
            for sg in (1, -1):
                W, nf, res = W_sub(sub, Y, L, sg * e, ch, n)
                key = f"{ch}|{n}|{sg * e:+.2f}"; rec["W"][key] = W; rec["flips"][key] = nf; rec["invres"] = max(rec["invres"], res)
    rec["cpu_s"] = time.process_time() - t; rec["meta"] = dict(python=platform.python_version(), numpy=np.__version__, scipy=scipy.__version__, system=platform.system())
    return rec


def jobs():
    return [(s, L, k) for s in NS for L in (16, 32, 48) for k in range(NS[s])]


def fname(a): return os.path.join(REC, f"{a[0]}_L{a[1]}_k{a[2]:03d}.json")


def run(stop_h=0.45):
    os.makedirs(REC, exist_ok=True); todo = [a for a in jobs() if not os.path.exists(fname(a))]
    todo.sort(key=lambda a: -a[1]); used = sum(json.load(open(os.path.join(REC, f)))["cpu_s"] for f in os.listdir(REC)) / 3600
    print("todo", len(todo), "used %.3f" % used, flush=True)
    with ProcessPoolExecutor(int(os.environ.get("MODELG_WORKERS", 4))) as ex:
        for r in ex.map(job, todo):
            json.dump(r, open(fname((r["sub"], r["L"], r["k"])), "w")); used += r["cpu_s"] / 3600
            if used > stop_h: print("IN-RUN STOP", flush=True); break
    print("done used %.3f" % used, flush=True)


def gates():
    out = {}
    L = 32; Y = points("Pexact", L, 999)
    cx = V.base_complex(Y, L); out["G1"] = abs(Wcx(cx) - V.W_of(cx, 0.0, 0.0, "cv", M)[0]) / abs(Wcx(cx))
    xi, g, qq = phi(0.12, L, "diag_t", 2); X, res = inv(Y, xi, L); out["G2"] = res
    R = V.points("R", L, None); cxr = V.base_complex(R, L)
    Wp, Wm, W0 = V.W_of(cxr, 0.12, 0.0, "cv", M)[0], V.W_of(cxr, -0.12, 0.0, "cv", M)[0], V.W_of(cxr, 0.0, 0.0, "cv", M)[0]
    out["G3_KR0"] = (Wp + Wm - 2 * W0) / 0.12 ** 2 / L ** 2
    out["pass"] = bool(out["G1"] <= 1e-12 and out["G2"] <= 1e-12 and abs(out["G3_KR0"] / 0.6175 - 1) <= 0.005)
    os.makedirs(OUT, exist_ok=True); json.dump(out, open(os.path.join(OUT, "gates.json"), "w"), indent=1); print(out)


# ---------------------------------------------------------------- scoring (frozen forecasts)
def K_of(rec, ch, n, e=0.12):
    W = rec["W"]; L = rec["L"]
    return (W[f"{ch}|{n}|{e:+.2f}"] + W[f"{ch}|{n}|{-e:+.2f}"] - 2 * rec["W0"]) / e ** 2 / L ** 2 / 0.5


def score():
    R = {}
    for f in os.listdir(REC):
        r = json.load(open(os.path.join(REC, f))); R.setdefault((r["sub"], r["L"]), []).append(r)
    def stat(sub, L, ch, n):
        v = np.array([K_of(r, ch, n) for r in R.get((sub, L), [])])
        return dict(mean=float(v.mean()), sem=float(v.std(ddof=1) / np.sqrt(len(v))) if len(v) > 1 else 0.0, maxabs=float(np.abs(v).max()), n=len(v))
    T = {f"{s}|L{L}|{ch}|{n}": stat(s, L, ch, n) for s in NS for (L, ch, n) in combos()}
    q = lambda L, n, ch: 2 * np.pi * n * np.linalg.norm(CH[ch][1]) / L
    S = {}
    S["A1"] = all(T[f"R|L32|{ch}|1"]["mean"] >= 0.2 for ch in CH)
    S["A2"] = all(T[f"Pfix|L32|{ch}|1"]["mean"] >= 0.2 and T[f"Pfix|L32|{ch}|1"]["mean"] >= 5 * T[f"Pfix|L32|{ch}|1"]["sem"] for ch in CH)
    S["A3"] = max(T[f"Pexact|L{L}|{ch}|{n}"]["maxabs"] for (L, ch, n) in combos()) <= 1e-6
    lo = [(n, T[f"Pmid|L32|long_x(x)|{n}"]["mean"] / q(32, n, "long_x(x)") ** 2) for n in (1, 2, 4)]
    qs = np.array([q(32, n, "long_x(x)") for n in (1, 2, 4)]); ks = np.array([abs(T[f"Pmid|L32|long_x(x)|{n}"]["mean"]) for n in (1, 2, 4)])
    slope = float(np.polyfit(np.log(qs), np.log(ks), 1)[0])
    S["A4"] = all(-0.16 <= c <= -0.04 for _, c in lo) and 1.6 <= slope <= 2.4
    fq = [T["Pmid|L16|long_x(x)|1"]["mean"], T["Pmid|L32|long_x(x)|2"]["mean"], T["Pmid|L48|long_x(x)|3"]["mean"]]; mu = np.mean(fq)
    S["A5"] = all(abs(x / mu - 1) <= 0.4 for x in fq)
    S["A6"] = all(abs(T[f"Pmid|L32|{ch}|1"]["mean"]) <= 0.05 * T[f"R|L32|{ch}|1"]["mean"] for ch in CH)
    rep = dict(A4_coeffs=lo, A4_slope=slope, A5_values=fq,
               R_q2_part={ch: [T[f"R|L32|{ch}|{n}"]["mean"] for n in ((1, 2) if ch == "diag_t" else (1, 2, 4))] for ch in CH},
               Pmid_q2_coeff={ch: [T[f"Pmid|L32|{ch}|{n}"]["mean"] / q(32, n, ch) ** 2 for n in ((1, 2) if ch == "diag_t" else (1, 2, 4))] for ch in CH},
               cpu_core_h=sum(r["cpu_s"] for v in R.values() for r in v) / 3600,
               invres_max=max(r["invres"] for v in R.values() for r in v))
    res = dict(scores={k: "pass" if v else "FAIL" for k, v in S.items()}, report=rep, table=T)
    json.dump(res, open(os.path.join(OUT, "EX-GC133_results.json"), "w"), indent=1, default=float)
    print(json.dumps(dict(scores=res["scores"], report=rep), indent=1, default=float))


if __name__ == "__main__":
    {"gates": gates, "run": lambda: run(float(sys.argv[2]) if len(sys.argv) > 2 else 0.45), "score": score}[sys.argv[1]]()
