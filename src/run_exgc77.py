"""EX-GC77 driver for the PI's PC: h = 0.2 (3 workers), then h = 0.15 (2 workers), then summary and recompute. Resumable
(a finished job's record is skipped). Plan: spec/EX-GC77_plan.md.

  python src/run_exgc77.py            (from the repo root; about 5 h for h = 0.2, then about 20 h for h = 0.15)
  python src/run_exgc77.py 0.2        (one spacing only)
"""
import hashlib, json, os, subprocess, sys, time
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]; SRC = ROOT / 'src'; OUT = ROOT / 'results/EX-GC77'; LOGS = ROOT / 'local_raw/EX-GC77/logs'
ENV = dict(os.environ, OMP_NUM_THREADS='1', OPENBLAS_NUM_THREADS='1', MKL_NUM_THREADS='1', NUMEXPR_NUM_THREADS='1')
JOBS = ['mov_c4', 'mov_c3', 'rest_c', 'mov_0', 'rest_0']
WORKERS = {0.2: 3, 0.15: 2}


def checks():
    sys.path.insert(0, str(SRC)); import run_exgc76 as r76
    r76.rest_state(); r76.build(); r76.check_kernel()        # 76's C1/C2 at h = 0.2 (kernel built once)
    import exgc77 as E
    for h in (0.2, 0.15):
        _, _, src = E.rest_state(h); print(f'C1 rest state h = {h}: {src} (sha OK)', flush=True)


def job(h, name):
    tag = f'h{h:g}_{name}'
    if (OUT / f'{tag}.json').exists():
        print('skip', tag, flush=True); return 0
    LOGS.mkdir(parents=True, exist_ok=True); t = time.time()
    with open(LOGS / f'{tag}.log', 'w') as log:
        rc = subprocess.run([sys.executable, str(SRC / 'exgc77.py'), str(h), name], cwd=ROOT, env=ENV, stdout=log, stderr=subprocess.STDOUT).returncode
    print(tag, 'rc', rc, f'{time.time() - t:.0f} s wall', flush=True); return rc


if __name__ == '__main__':
    checks(); hs = [float(sys.argv[1])] if len(sys.argv) > 1 else [0.2, 0.15]; rcs = []
    for h in hs:
        w = int(os.environ.get('MODELG_WORKERS', WORKERS[h])) if h == 0.2 else WORKERS[h]
        print(f'h = {h}: {len(JOBS)} jobs with {w} workers; logs in {LOGS}', flush=True)
        with ThreadPoolExecutor(w) as ex:
            rcs += list(ex.map(lambda n: job(h, n), JOBS))
    print('return codes', rcs, flush=True)
    if all(r == 0 for r in rcs):
        for s in ('exgc77_summary.py', 'exgc77_recompute.py'):
            subprocess.run([sys.executable, str(SRC / s)], cwd=ROOT, env=ENV, check=True)
