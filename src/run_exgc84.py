"""EX-GC84 Stage A driver for the PI's PC (Windows; run from an "x64 Native Tools Command Prompt" so the C++ kernel builds).

  python src/run_exgc84.py

1. setup (main process): control knot re-optimised on the 12.0 box, equal-energy states, timing benchmark.
   Stops if the projected Stage A total exceeds the 12 core-h cap.
2. four jobs in parallel (one core each, well under 13 GB): pulse (A1), control r T=4 (A2), c T=16 and d T=16 (A3).
Logs in local_raw/EX-GC84/, records in results/EX-GC84/.
"""
import json, os, subprocess, sys, time
from pathlib import Path
ROOT = Path(__file__).resolve().parents[1]; LOG = ROOT / 'local_raw/EX-GC84'; LOG.mkdir(parents=True, exist_ok=True)
CAP = 12.0
py = sys.executable; env = dict(os.environ, OMP_NUM_THREADS='1', OPENBLAS_NUM_THREADS='1', MKL_NUM_THREADS='1')


def main():
    t0 = time.time(); print('setup ...', flush=True)
    subprocess.run([py, 'src/exgc84.py', 'setup'], cwd=ROOT, env=env, check=True)
    s = json.loads((ROOT / 'results/EX-GC84/setup.json').read_text())
    print(f"projected Stage A: {s['projected_core_h']:.2f} core-h (cap {CAP})", flush=True)
    if s['projected_core_h'] + s['setup_cpu_s'] / 3600 > CAP:
        print('STOP: projection exceeds the cap; nothing evolved. Tell Claude.', flush=True); return
    jobs = [('pulse', ['pulse']), ('control', ['run', 'r', '4']), ('c', ['run', 'c', '16']), ('d', ['run', 'd', '16'])]
    procs = []
    for name, args in jobs:
        f = open(LOG / f'{name}.log', 'w'); procs.append((name, subprocess.Popen([py, 'src/exgc84.py'] + args, cwd=ROOT, env=env, stdout=f, stderr=subprocess.STDOUT), f))
    for name, p, f in procs:
        rc = p.wait(); f.close(); print(f'{name} finished rc={rc} after {(time.time()-t0)/3600:.2f} h', flush=True)
    print('ALLDONE', flush=True)


if __name__ == '__main__':
    main()
