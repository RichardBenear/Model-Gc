"""EX-GC141 driver (exploratory, for the PI PC): is the exact-geodesic random spinor construction (exgc139) exactly
relabelling-invariant in 4D?  Plan spec/EX-GC141_plan.md.  CVM, our construction.
  PowerShell:  $env:MODELG_WORKERS=8; python src/exgc141_run.py run 11     (resumable per record; 11 = core-h stop)
Each pure-gauge job: flat space written in wavy coordinates (metric 'gauge': x0 -> x0 + (eps/k) sin k x2, a
mixed-direction shift; 'gaugez': x2 -> x2 + (eps/k) sin k x2, longitudinal), Poisson points in those coordinates,
curved construction with that metric, versus the flat construction on the mapped (flat) points.  Exact invariance
means equal ln|det| sample by sample at every mass."""
import os
for _k in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS"): os.environ[_k] = "1"
import sys, json, time, platform
from multiprocessing import Pool
from pathlib import Path
ROOT = Path(__file__).resolve().parents[1]; sys.path.insert(0, str(ROOT / 'src'))
import numpy as np, scipy, exgc137 as A, exgc137b as B, exgc139 as N
REC = Path(os.environ.get('GC141_REC', ROOT / 'results/EX-GC141/records'))
MS = (0.0, 0.6, 0.9, 1.2); d = 4
# (tag, L, metric kind, eps, ns RK4 steps, engine, samples, seed base)
POINTS = [('T4', 4, 'gauge', 0.3, 24, 'exact', 6, 141004000), ('Z4', 4, 'gaugez', 0.3, 24, 'exact', 6, 141004100),
          ('T5', 5, 'gauge', 0.3, 24, 'exact', 5, 141005000), ('Z5', 5, 'gaugez', 0.3, 24, 'exact', 5, 141005100),
          ('T6', 6, 'gauge', 0.3, 24, 'exact', 3, 141006000), ('Z6', 6, 'gaugez', 0.3, 24, 'exact', 3, 141006100),
          ('T4e5', 4, 'gauge', 0.5, 24, 'exact', 3, 141004200),
          ('Z4n48', 4, 'gaugez', 0.3, 48, 'exact', 3, 141004100),        # same seeds as Z4 samples 0-2
          ('C4old', 4, 'gauge', 0.3, 0, 'old', 2, 141004000)]            # control: GC137 B1 construction, T4 seeds 0-1
META = lambda: dict(platform=platform.platform(), python=platform.python_version(), numpy=np.__version__, scipy=scipy.__version__)


def jobs():
    J = [('gate', 0)]; mx = max(p[6] for p in POINTS)
    for s in range(mx):                                   # interleaved, so a stop leaves balanced points
        for p in POINTS:
            if s < p[6]: J.append((p[0], s))
    return J


def name(j): return f"{j[0]}_{j[1]:03d}.json"


def build(X, met, L, eng, ns):
    if eng == 'old': return B.Curved(X, met, L)
    return N.Curved(X, met, L, ns=ns)


def stats(C):
    return dict(inc=int(C.incomplete), one=int(C.onesided), zero=float(C.zero_star), res=float(getattr(C, 'shoot_res', 0.0)),
                dropped=int(getattr(C, 'dropped', 0)), N=int(C.N), E=int(len(C.l)), sumV=float(C.V.sum()))


def job(j):
    tag, s = j; t0 = time.process_time(); out = {}
    if tag == 'gate':
        rng = np.random.default_rng(141999999); L = 4
        X = rng.random((rng.poisson(L ** d), d)) * L
        met = B.Metric('tt', eps=0.3, L=L, d=d, n=1); C = N.Curved(X, met, L); H = C.operator(0.0, r=0.0)
        out['antiherm'] = float(abs(H + H.conj().T).max()); out['stats'] = stats(C)
        G_ = B.gam(4); w = np.array([0.3, -0.7, 0.2, 0.5])
        out['spin_lift'] = float(max(np.abs(C.U[e] @ np.tensordot(w, G_, 1) @ np.linalg.inv(C.U[e]) - np.tensordot(C.R[e] @ w, G_, 1)).max() for e in range(0, len(C.l), 97)))
        # constant metric: the exact construction must equal the GC137 B1 engine (same edges, same ln|det|)
        Mc = np.eye(4) + 0.15 * (np.ones((4, 4)) - np.eye(4)); mc = B.Metric('const', L=L, d=d, M=Mc)
        Xc = B.sample_points(mc, L, rng); C1 = N.Curved(Xc, mc, L); C2 = B.Curved(Xc, mc, L)
        out['const_vs_old'] = float(max(abs(A.logdet(C1.operator(m)) - A.logdet(C2.operator(m))) for m in MS))
    else:
        p = {q[0]: q for q in POINTS}[tag]; _, L, kind, eps, ns, eng, _, sb = p
        rng = np.random.default_rng(sb + s); Yf = rng.random((rng.poisson(L ** d), d)) * L
        for e in (eps, -eps):
            met = B.Metric(kind, eps=e, L=L, d=d, n=1); X = met.remap(Yf)
            C = build(X, met, L, eng, ns); C0 = build(met.phi(X) % L, B.Metric('flat', L=L, d=d), L, eng, ns)
            out[str(e)] = dict(F={str(m): A.logdet(C.operator(m)) for m in MS}, Fflat={str(m): A.logdet(C0.operator(m)) for m in MS},
                               curved=stats(C), flat=stats(C0))
    return dict(tag=tag, s=s, out=out, cpu_s=time.process_time() - t0, meta=META())


def safe_job(j):
    """a failed job is recorded with its error, not retried; the scorer counts it as a lost sample"""
    t0 = time.process_time()
    try: return job(j)
    except Exception as ex: return dict(tag=j[0], s=j[1], out={}, error=repr(ex), cpu_s=time.process_time() - t0, meta=META())


def run(stop_h):
    REC.mkdir(parents=True, exist_ok=True); todo = [j for j in jobs() if not (REC / name(j)).exists()]
    used = sum(json.loads(p.read_text())['cpu_s'] for p in REC.glob('*.json')) / 3600; print('todo', len(todo), 'used %.3f' % used, flush=True)
    W = int(os.environ.get('MODELG_WORKERS', 4))
    with Pool(W) as pool:
        for r in pool.imap_unordered(safe_job, todo):
            (REC / name((r['tag'], r['s']))).write_text(json.dumps(r) + '\n'); used += r['cpu_s'] / 3600
            print(r['tag'], r['s'], '%.0f s' % r['cpu_s'], r.get('error', ''), 'used %.3f' % used, flush=True)
            if used + (W - 1) * float(os.environ.get('GC141_RESERVE_S', 1000)) / 3600 >= stop_h:   # ~1000 s = a mean job on the PC
                print('STOP at %.3f core-h' % used, flush=True); pool.terminate(); break


if __name__ == '__main__':
    if sys.argv[1] == 'run': run(float(sys.argv[2]) if len(sys.argv) > 2 else 11.0)
    elif sys.argv[1] == 'one':                                # smoke test: python src/exgc141_run.py one TAG S
        r = safe_job((sys.argv[2], int(sys.argv[3]))); print(json.dumps(r)[:1500])
