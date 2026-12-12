"""EX-GC143 driver (exploratory, cloud): photon dispersion on the random (Poisson) substrate vs the regular lattice.
Plan spec/EX-GC143_plan.md.  CVM, our construction.
  MODELG_WORKERS=4 python src/exgc143_run.py run 2.2         (resumable per record; 2.2 = core-h stop)
Each job builds one substrate sample and records r = (lam/k^2 - 1)/k^2 for each polarisation, direction and k,
where lam is the photon eigenvalue (omega^2 in 3D space-random / continuous time; Euclidean kernel eigenvalue in 4D)."""
import os
for _k in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS"): os.environ[_k] = "1"
import sys, json, time, platform
from multiprocessing import Pool
from pathlib import Path
ROOT = Path(__file__).resolve().parents[1]; sys.path.insert(0, str(ROOT / 'src'))
import numpy as np, scipy, exgc143 as P
REC = Path(os.environ.get('GC143_REC', ROOT / 'results/EX-GC143/records'))
K3 = (0.025, 0.05, 0.1, 0.2)
D3 = {'100': (1, 0, 0), '110': (1, 1, 0), '111': (1, 1, 1)}
# (tag, substrate, d, L, samples, seed base, {dir: ks})
POINTS = [('A3R', 'R', 3, 3, 1, None, {k: K3 for k in D3}),
          ('A3L4', 'P', 3, 4, 40, 143034000, {k: K3 for k in D3}),
          ('A3L8', 'P', 3, 8, 40, 143038000, {k: K3 for k in D3}),
          ('A3L12', 'P', 3, 12, 16, 143031200, {k: K3 for k in D3}),
          ('B4R', 'R', 4, 3, 1, None, {'1000': (0.05, 0.1), '1100': (0.1,), '1111': (0.05, 0.1)}),
          ('B4L4', 'P', 4, 4, 40, 143044000, {'1000': (0.1,), '1100': (0.1,), '1111': (0.05, 0.1)}),
          ('B4L5', 'P', 4, 5, 12, 143045000, {'1000': (0.1,), '1111': (0.1,)})]
META = lambda: dict(platform=platform.platform(), python=platform.python_version(), numpy=np.__version__, scipy=scipy.__version__)


def unit(name):
    v = np.array([int(c) for c in name], float) if len(name) == 4 else np.array(D3[name], float)
    return v / np.linalg.norm(v)


def jobs():
    J = [('gate', 0)]; order = ['A3R', 'B4R', 'A3L4', 'A3L8', 'A3L12', 'B4L4', 'B4L5']; pts = {p[0]: p for p in POINTS}
    for tag in order:
        for s in range(pts[tag][4]): J.append((tag, s))
    return J


def name(j): return f"{j[0]}_{j[1]:03d}.json"


def job(j):
    tag, s = j; t0 = time.process_time(); out = {}
    if tag == 'gate':
        for sub, d, L, seed in (('R', 3, 3, None), ('P', 3, 6, 143999990), ('R', 4, 3, None), ('P', 4, 4, 143999991)):
            b = P.build(sub, L, d, seed); n = np.ones(d) / np.sqrt(d); k = 0.1 * n
            r = P.modes(b, k, check=True); lam_f, info = P.lam_fast(b, k); lam_m, _ = P.lam_fast(b, -k)
            lam_p, rp = P.lam_photon(b, k)
            out[f"{sub}{d}L{L}"] = dict(KG=r['KG'], herm=r['herm'], fast_vs_penalty=float(np.max(abs(lam_f - lam_p)) / 0.01),
                                       plus_minus=float(np.max(abs(lam_f - lam_m)) / 0.01), nconv=info['nconv'],
                                       gauge_gap=float(np.min(rp['lam'][d - 1:]) / 0.01))
    else:
        p = {q[0]: q for q in POINTS}[tag]; _, sub, d, L, _, sb, plan = p
        b = P.build(sub, L, d, None if sb is None else sb + s); rows = []
        for dn, ks in plan.items():
            for kk in ks:
                lam, info = P.lam_fast(b, kk * unit(dn))
                rows.append(dict(dir=dn, k=kk, lam=lam.tolist(), r=((lam / kk ** 2 - 1) / kk ** 2).tolist(), **info))
        out = dict(rows=rows, n=b['cx'].n, seed=None if sb is None else sb + s)
    return dict(tag=tag, s=s, out=out, cpu_s=time.process_time() - t0, meta=META())


def safe_job(j):
    t0 = time.process_time()
    try: return job(j)
    except Exception as ex: return dict(tag=j[0], s=j[1], out={}, error=repr(ex), cpu_s=time.process_time() - t0, meta=META())


def run(stop_h):
    REC.mkdir(parents=True, exist_ok=True); todo = [j for j in jobs() if not (REC / name(j)).exists()]
    used = sum(json.loads(p.read_text())['cpu_s'] for p in REC.glob('*.json')) / 3600; print('todo', len(todo), 'used %.3f' % used, flush=True)
    if (REC / name(('gate', 0))).exists() is False and ('gate', 0) in todo:
        g = safe_job(('gate', 0)); (REC / name(('gate', 0))).write_text(json.dumps(g) + '\n'); used += g['cpu_s'] / 3600
        print('gate', json.dumps(g['out']), flush=True); todo.remove(('gate', 0))
    W = int(os.environ.get('MODELG_WORKERS', 4))
    with Pool(W) as pool:
        for r in pool.imap(safe_job, todo):                       # ordered: a stop cuts the last point (B4L5) first
            (REC / name((r['tag'], r['s']))).write_text(json.dumps(r) + '\n'); used += r['cpu_s'] / 3600
            print(r['tag'], r['s'], '%.0f s' % r['cpu_s'], r.get('error', ''), 'used %.3f' % used, flush=True)
            if used + (W - 1) * float(os.environ.get('GC143_RESERVE_S', 400)) / 3600 >= stop_h:
                print('STOP at %.3f core-h' % used, flush=True); pool.terminate(); break


if __name__ == '__main__':
    if sys.argv[1] == 'run': run(float(sys.argv[2]) if len(sys.argv) > 2 else 2.2)
    elif sys.argv[1] == 'one':
        r = safe_job((sys.argv[2], int(sys.argv[3]))); print(json.dumps(r)[:2000])
