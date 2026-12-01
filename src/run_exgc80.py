"""EX-GC80 runner (resumable). Knots are tightened in parallel across h; force jobs run h = 0.2 three at a time,
finer h one at a time (memory). The full-step cross-check of 79 is switched off (79's C5 passed to 3e-8).
  python src/run_exgc80.py"""
import json, os, subprocess, sys, time
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
ROOT = Path(__file__).resolve().parents[1]; SRC = ROOT / 'src'; OUT = ROOT / 'results/EX-GC80'; LOGS = ROOT / 'local_raw/EX-GC80/logs'
ENV = dict(os.environ, EXGC79_FULL_MAX_N='0')
HS = (0.2, 0.15, 0.12, 0.1); PAIR = ('rest', 'mov4', 'mov3'); W = int(os.environ.get('MODELG_WORKERS', 3))


def call(args, tag):
    LOGS.mkdir(parents=True, exist_ok=True); t = time.time()
    with open(LOGS / f'{tag}.log', 'w') as log:
        rc = subprocess.run([sys.executable, str(SRC / 'exgc80.py')] + [str(a) for a in args], cwd=ROOT, env=ENV, stdout=log, stderr=subprocess.STDOUT).returncode
    print(tag, 'rc', rc, f'{time.time() - t:.0f} s wall', flush=True); return rc


def force(part, h, s, job, d=9.6, Lm=12.0, LF=16.2, G=0.01):
    f = OUT / f'{part}_s{s}_LF{LF:g}_G{G:g}' / f'h{h:g}_d{d:g}_L{Lm:g}_{job}.json'
    return 0 if f.exists() else call(['force', part, h, s, job, d, Lm, LF, G], f'{part}_s{s}_LF{LF:g}_G{G:g}_h{h:g}_d{d:g}_{job}')


def stage(s, hs):
    with ThreadPoolExecutor(len(hs)) as ex:
        list(ex.map(lambda h: 0 if (OUT / f'knot_h{h:g}_s{s}.json').exists() else call(['knot', h, s], f'knot_h{h:g}_s{s}'), hs))
    for h in hs:
        with ThreadPoolExecutor(W if h >= 0.2 else 1) as ex:
            list(ex.map(lambda j: force('A', h, s, j), PAIR))


def R4(s, h):
    r = {j: json.loads((OUT / f'A_s{s}_LF16.2_G0.01' / f'h{h:g}_d9.6_L12_{j}.json').read_text()) for j in ('rest', 'mov4')}
    return r['mov4']['F_grav']['0.005'][0] / r['rest']['F_grav']['0.005'][0] / (1 - 0.04) ** 0.5


if __name__ == '__main__':
    stage(1, HS); stage(2, HS)
    s3 = [h for h in HS if abs(R4(2, h) - R4(1, h)) > 5e-4]          # registered stage rule
    print('stage 3 at', s3, flush=True)
    if s3:
        stage(3, s3)
    final = {h: (3 if h in s3 else 2) for h in HS}; (OUT / 'final_stage.json').write_text(json.dumps({f'{h:g}': s for h, s in final.items()}) + '\n')
    sB = final[0.15]
    with ThreadPoolExecutor(1) as ex:
        list(ex.map(lambda a: force(*a), [('B', 0.15, sB, j, d, 13.2) for d in (8.4, 9.6, 12.0) for j in PAIR]
                    + [('C', 0.15, sB, j, 12.0, 13.2, 21.0) for j in PAIR] + [('C', 0.15, sB, j, 9.6, 13.2, 16.2, 0.005) for j in PAIR]))
    subprocess.run([sys.executable, str(SRC / 'exgc80_summary.py')], cwd=ROOT); subprocess.run([sys.executable, str(SRC / 'exgc80_recompute.py')], cwd=ROOT)
