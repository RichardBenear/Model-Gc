"""EX-GC79 runner (resumable): builds the four rest knots in the main process, then runs the jobs with
MODELG_WORKERS workers per spacing (h = 0.1 one at a time for memory), then summary and recompute.
  python src/run_exgc79.py            (all)      python src/run_exgc79.py 0.2   (one spacing's part A only)"""
import os, subprocess, sys, time
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
ROOT = Path(__file__).resolve().parents[1]; SRC = ROOT / 'src'; OUT = ROOT / 'results/EX-GC79'; LOGS = ROOT / 'local_raw/EX-GC79/logs'
sys.path.insert(0, str(SRC))
HS = (0.2, 0.15, 0.12, 0.1)
A = ('rest', 'mov4', 'mov3', 's_rest', 's_mov4', 's_mov3')
EXTRA = [(0.2, 'v_mov4', 9.6, 12.0), (0.2, 'v_mov3', 9.6, 12.0)] + [(0.2, j, d, 12.8) for d in (8.0, 9.6, 11.2) for j in ('rest', 's_rest')]


def job(h, name, d=9.6, Lm=None):
    Lm = Lm or d / 2 + 7.2; tag = f'h{h:g}_d{d:g}_L{Lm:g}_{name}'
    if (OUT / f'{tag}.json').exists():
        print('skip', tag, flush=True); return 0
    LOGS.mkdir(parents=True, exist_ok=True); t = time.time()
    with open(LOGS / f'{tag}.log', 'w') as log:
        rc = subprocess.run([sys.executable, str(SRC / 'exgc79.py'), str(h), name, str(d), str(Lm)], cwd=ROOT, stdout=log, stderr=subprocess.STDOUT).returncode
    print(tag, 'rc', rc, f'{time.time() - t:.0f} s wall', flush=True); return rc


if __name__ == '__main__':
    import exgc79 as M
    hs = [float(sys.argv[1])] if len(sys.argv) > 1 else list(HS); w = int(os.environ.get('MODELG_WORKERS', 3)); rcs = []
    for h in hs:
        M.rest_knot(h); print('rest knot', h, 'ready', flush=True)
    for h in hs:
        with ThreadPoolExecutor(w if h >= 0.2 else 1) as ex:     # h < 0.2 one at a time (memory: 8.6 GB measured for 78's h = 0.15 job)
            rcs += list(ex.map(lambda n: job(h, n), A))
    if len(hs) == len(HS):
        with ThreadPoolExecutor(w) as ex:
            rcs += list(ex.map(lambda a: job(*a), EXTRA))
        subprocess.run([sys.executable, str(SRC / 'exgc79_summary.py')], cwd=ROOT); subprocess.run([sys.executable, str(SRC / 'exgc79_recompute.py')], cwd=ROOT)
    print('return codes', rcs, flush=True)
