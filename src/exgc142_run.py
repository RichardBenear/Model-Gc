"""EX-GC142 driver (exploratory, cloud): lapse stiffness of the counted photon (Maxwell) vacuum.
Plan spec/EX-GC142_plan.md.  CVM, our construction.
  MODELG_WORKERS=4 python src/exgc142_run.py run 0.45      (resumable per record; 0.45 = core-h stop)
Jobs: 'gate' (G1-G4 at L = 16), 'dev8' (block-route rows at L = 8 for the separate full-3D recompute), and one
production job per (L, rule) for L = 48, 64 and rule G, A, each with j = 1-4."""
import os
for _k in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS"): os.environ[_k] = "1"
import sys, json, time, platform
from multiprocessing import Pool
from pathlib import Path
ROOT = Path(__file__).resolve().parents[1]; sys.path.insert(0, str(ROOT / 'src'))
import numpy as np, scipy, exgc142 as P
REC = Path(os.environ.get('GC142_REC', ROOT / 'results/EX-GC142/records'))
JOBS = [('gate', 16, 'G'), ('dev8', 8, 'G'), ('dev8', 8, 'A'),
        ('prod', 48, 'G'), ('prod', 48, 'A'), ('prod', 64, 'G'), ('prod', 64, 'A')]
META = lambda: dict(platform=platform.platform(), python=platform.python_version(), numpy=np.__version__, scipy=scipy.__version__)


def name(j): return f"{j[0]}_L{j[1]}_{j[2]}.json"


def gate(L):
    TR, Cs, n0s = P.setup(L, True); out = {}
    # G1 free dispersion: nonzero flat eigenvalues = 2 polarisations x khat^2, khat^2 = 4 sum sin^2(p/2)
    err = 0.0; px = 2 * np.pi * np.arange(L) / L
    for i, (k, _) in enumerate(TR):
        w2 = np.sort(P.block_omega(L, np.ones(L), 'G', *k, C=Cs[i])[1])[n0s[i]:]
        kh = 4 * np.sin(px / 2) ** 2 + 4 * np.sin(k[0] / 2) ** 2 + 4 * np.sin(k[1] / 2) ** 2
        ex = np.sort(np.concatenate([kh, kh])); ex = ex[len(ex) - len(w2):]
        err = max(err, float(np.abs(w2 - ex).max()))
    out['G1_dispersion_err'] = err
    # G2 gauge-mode count and gap in perturbed blocks (both rules, eps = 0.02, j = 1 and 3)
    worst_small, worst_gap = 0.0, np.inf
    for rule in 'GA':
        for j in (1, 3):
            N = 1 + 0.02 * np.cos(2 * np.pi * j * np.arange(L) / L)
            for i, (k, _) in enumerate(TR):
                w2 = np.sort(P.block_omega(L, N, rule, *k, C=Cs[i])[1])
                worst_small = max(worst_small, float(np.abs(w2[:n0s[i]]).max()))
                worst_gap = min(worst_gap, float(w2[n0s[i]]))
    out['G2_max_gauge_eig'] = worst_small; out['G2_min_gap'] = worst_gap
    # G3 uniform scaling: E0(N = 1.1) = 1.21 E0(1), so the LNO-renormalised uniform energy vanishes
    e1 = P.E0(np.ones(L), 'G', TR, Cs, n0s); e11 = P.E0(1.1 * np.ones(L), 'G', TR, Cs, n0s)
    out['G3_uniform_rel'] = abs(e11 - 1.21 * e1) / abs(e1)
    out['n0_counts'] = sorted(set(n0s)); return out


def work(j):
    f = REC / name(j)
    if f.exists(): return json.loads(f.read_text())['cpu_s']
    t0 = time.process_time(); kind, L, rule = j
    if kind == 'gate': rec = dict(job=list(j), gates=gate(L))
    else:
        TR, Cs, n0s = P.setup(L, True)
        rows = [P.Pi(L, jj, rule, TR, Cs, n0s) for jj in (1, 2, 3, 4)]
        rec = dict(job=list(j), rows=rows, fit=P.fitK(rows), eps1=rows[0]['eps1'])
    rec['cpu_s'] = time.process_time() - t0; rec['meta'] = META()
    f.write_text(json.dumps(rec, indent=1, default=float) + '\n'); return rec['cpu_s']


def run(stop_h):
    REC.mkdir(parents=True, exist_ok=True); W = int(os.environ.get('MODELG_WORKERS', 2))
    used = sum(json.loads((REC / name(j)).read_text())['cpu_s'] for j in JOBS if (REC / name(j)).exists()) / 3600
    todo = [j for j in JOBS if not (REC / name(j)).exists()]
    print(f'used {used:.4f} core-h, {len(todo)} jobs to do, {W} workers', flush=True)
    with Pool(W) as pool:
        for c in pool.imap_unordered(work, todo):
            used += c / 3600; print(f'job done {c:.1f} s, ledger {used:.4f} core-h', flush=True)
            if used >= stop_h: print('STOP: core-h stop reached'); pool.terminate(); break
    (REC.parent / 'ledger.json').write_text(json.dumps(dict(core_h=used, stop_h=stop_h, meta=META()), indent=1) + '\n')


if __name__ == '__main__':
    if sys.argv[1] == 'run': run(float(sys.argv[2]))
