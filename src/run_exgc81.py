"""EX-GC81 runner (resumable): h = 0.2 three at a time, finer h one at a time (memory); then summary and recompute."""
import os, subprocess, sys, time
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
ROOT = Path(__file__).resolve().parents[1]; SRC = ROOT / 'src'; OUT = ROOT / 'results/EX-GC81'; LOGS = ROOT / 'local_raw/EX-GC81/logs'
ENV = dict(os.environ, EXGC79_FULL_MAX_N='0'); PAIR = ('rest', 'mov4', 'mov3')


def job(part, h, j, d, Lm, G):
    f = OUT / f'{part}_s2_LF16.2_G{G:g}' / f'h{h:g}_d{d:g}_L{Lm:g}_{j}.json'
    if f.exists():
        return 0
    LOGS.mkdir(parents=True, exist_ok=True); tag = f'{part}_G{G:g}_h{h:g}_d{d:g}_L{Lm:g}_{j}'; t = time.time()
    with open(LOGS / f'{tag}.log', 'w') as log:
        rc = subprocess.run([sys.executable, str(SRC / 'exgc81.py'), part, str(h), j, str(d), str(Lm), str(G)], cwd=ROOT, env=ENV, stdout=log, stderr=subprocess.STDOUT).returncode
    print(tag, 'rc', rc, f'{time.time() - t:.0f} s wall', flush=True); return rc


if __name__ == '__main__':
    # 1. the frozen forecast (80's C geometry), first
    for j in PAIR:
        job('F', 0.15, j, 9.6, 13.2, 0.0025)
    # 2. the G x h grid (79/80 A geometry)
    for G in (0.005, 0.0025):
        with ThreadPoolExecutor(3) as ex:
            list(ex.map(lambda j: job('A', 0.2, j, 9.6, 12.0, G), PAIR))
        for h in (0.15, 0.12, 0.1):
            for j in PAIR:
                job('A', h, j, 9.6, 12.0, G)
    # 3. single-knot baseline at the weakest field
    for j in ('s_rest', 's_mov4'):
        job('A', 0.15, j, 9.6, 12.0, 0.0025)
    subprocess.run([sys.executable, str(SRC / 'exgc81_summary.py')], cwd=ROOT); subprocess.run([sys.executable, str(SRC / 'exgc81_recompute.py')], cwd=ROOT)
