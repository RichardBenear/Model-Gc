"""EX-GC138 driver (exploratory): 2+1D curved one-G test.  Plan spec/EX-GC138_plan.md.
  python src/exgc138_run.py run [stop_h]     (resumable per record)"""
import os
for _k in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS"): os.environ[_k] = "1"
import sys, json, time, platform
from multiprocessing import Pool
from pathlib import Path
ROOT = Path(__file__).resolve().parents[1]; sys.path.insert(0, str(ROOT / 'src'))
import numpy as np, scipy, exgc137 as A, exgc137b as B, exgc137c as Cc, exgc137geo as Gq
REC = Path(os.environ.get('GC138_REC', ROOT / 'results/EX-GC138/records'))
MS = (0.3, 0.6, 0.9, 1.2); PV = [(0.3, 1.0), (0.6, -2.0), (0.9, 9 / 7), (1.2, -2 / 7)]; EPS = 0.5; d = 3
POINTS = [(12, 0, ('tt1',), 20), (12, 1, ('tt1', 'conf1'), 30), (16, 1, ('tt1', 'conf1'), 30), (16, 2, ('tt1', 'conf1'), 15)]
CUTS = {9: 6, 13: 8}            # cutoff -> Nz per unit L / ... Nz = round(cut * L * 2 / pi) rounded to even
META = lambda: dict(platform=platform.platform(), python=platform.python_version(), numpy=np.__version__, scipy=scipy.__version__)


def Nz(cut, L): n = int(round(2 * cut * L / np.pi)); return n + (n % 2)


def jobs():
    J = [('gate', 12, 0, 0)] + [('cont', L, n, cut) for L, n, _, _ in POINTS for cut in (9, 13)]
    J += [('gauge', 12, 1, s) for s in range(6)]
    mx = max(p[3] for p in POINTS)
    for s in range(mx):
        for L, n, ch, ns in POINTS:
            if s < ns: J.append(('lat', L, n, s))
    return J


def name(j): return f"{j[0]}_L{j[1]}_n{j[2]}_{j[3]:04d}.json"


def job(j):
    kind, L, n, s = j; t0 = time.process_time(); out = {}
    ch = {(p[0], p[1]): p[2] for p in POINTS}.get((L, n), ('tt1', 'conf1'))
    if kind == 'lat':
        rng = np.random.default_rng(138000000 + 1000 * L + 10 * n + s); X = rng.random((rng.poisson(L ** d), d)) * L
        for k, e in [('flat', 0.0)] + [(c, x) for c in ch for x in (EPS, -EPS)]:
            met = B.Metric(k, eps=e, L=L, d=d, n=n); C = B.Curved(met.remap(X), met, L)
            out['0' if k == 'flat' else f'{k}_{e}'] = dict(n=len(X), F={str(m): A.logdet(C.operator(m)) for m in MS}, inc=C.incomplete, one=C.onesided, zero=C.zero_star)
    elif kind == 'gauge':
        rng = np.random.default_rng(138900000 + s); X = rng.random((rng.poisson(L ** d), d)) * L
        for e in (0.3, -0.3):
            met = B.Metric('gauge', eps=e, L=L, d=d, n=n); C = B.Curved(X, met, L); C0 = B.Curved(met.phi(X) % L, B.Metric('flat', L=L, d=d), L)
            out[str(e)] = dict(F={str(m): A.logdet(C.operator(m)) for m in MS}, Fflat={str(m): A.logdet(C0.operator(m)) for m in MS}, inc=C.incomplete + C0.incomplete)
    elif kind == 'cont':
        cut = s; nz = Nz(cut, L); F0 = {str(m): Cc.logdet_curved(B.Metric('flat', L=L, d=d), L, m, cut, nz) for m in MS}; out['0'] = F0
        for c in ch:
            for e in (EPS, -EPS):
                out[f'{c}_{e}'] = {str(m): Cc.logdet_curved(B.Metric(c, eps=e, L=L, d=d, n=n), L, m, cut, nz) for m in MS}
        out['Nz'] = nz
    else:                                                     # gate
        rng = np.random.default_rng(138999999); X = rng.random((rng.poisson(12 ** 3), 3)) * 12
        met = B.Metric('tt1', eps=EPS, L=12, d=3, n=1); C = B.Curved(X, met, 12); H = C.operator(0.0, r=0.0)
        out['antiherm'] = float(abs(H + H.conj().T).max())
        mc = B.Metric('conf', eps=0.3, L=12., d=3); z = np.linspace(0, 12, 41); R, _, _ = Gq.curvature(mc, z)
        kk = mc.k; s_ = 0.3 * np.cos(kk * z); sp_ = -0.3 * kk * np.sin(kk * z); spp = -0.3 * kk * kk * np.cos(kk * z)
        out['curv_check'] = float(np.abs(R - (-4 * np.exp(-2 * s_) * (spp + 0.5 * sp_ ** 2))).max())
        out['geo'] = {f'L{L}_n{n}_{c}': {str(e): Gq.integrals(B.Metric(c, eps=e, L=L, d=3, n=n), L) for e in (EPS, -EPS)} for L, n, ch_, _ in POINTS for c in ch_}
    return dict(kind=kind, L=L, n=n, s=s, out=out, cpu_s=time.process_time() - t0, meta=META())


def run(stop_h):
    REC.mkdir(parents=True, exist_ok=True); todo = [j for j in jobs() if not (REC / name(j)).exists()]
    used = sum(json.loads(p.read_text())['cpu_s'] for p in REC.glob('*.json')) / 3600; print('todo', len(todo), 'used %.3f' % used, flush=True)
    W = int(os.environ.get('MODELG_WORKERS', 4))
    with Pool(W, maxtasksperchild=20) as pool:
        for r in pool.imap_unordered(job, todo):
            (REC / name((r['kind'], r['L'], r['n'], r['s']))).write_text(json.dumps(r) + '\n'); used += r['cpu_s'] / 3600
            print(r['kind'], r['L'], r['n'], r['s'], '%.0f s' % r['cpu_s'], 'used %.3f' % used, flush=True)
            if used + (W - 1) * 400 / 3600 >= stop_h:
                print('STOP at %.3f core-h' % used, flush=True); pool.terminate(); break


if __name__ == '__main__':
    if sys.argv[1] == 'run': run(float(sys.argv[2]) if len(sys.argv) > 2 else 7.5)
