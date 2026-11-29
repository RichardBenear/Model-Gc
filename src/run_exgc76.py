"""EX-GC76 driver for the PI's PC: checks, then the five pair runs in parallel, then summary and recompute. Resumable (a
finished run's record is skipped). Plan: spec/EX-GC76_plan.md.

  python src/run_exgc76.py            (from the repo root; about 9 h wall with 5 workers)

Needs MSVC for the kernel (as for 26D-26F). If `cl` is not on PATH the script finds vcvars64.bat with vswhere.
"""
import hashlib, json, os, shutil, subprocess, sys, time
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]; SRC = ROOT / 'src'; OUT = ROOT / 'results/EX-GC76'; RAW = ROOT / 'local_raw/EX-GC75'
LOGS = ROOT / 'local_raw/EX-GC76/logs'
ENV = dict(os.environ, OMP_NUM_THREADS='1', OPENBLAS_NUM_THREADS='1', MKL_NUM_THREADS='1', NUMEXPR_NUM_THREADS='1')
JOBS = ['mov_c4', 'mov_c3', 'rest_c', 'mov_0', 'rest_0']


def rest_state():
    want = json.loads((ROOT / 'results/EX-GC75/rest_h0.2.json').read_text())['sha256']; dst = RAW / 'rest_B1_h0.2_L7.npy'
    RAW.mkdir(parents=True, exist_ok=True)
    for src in (dst, ROOT / 'local_raw/EX-GC26D/rest_B1_h0.2_L7.npy', ROOT / 'local_raw/EX-GC26E1/rest_B1_h0.2_L7.npy'):
        if src.exists() and hashlib.sha256(src.read_bytes()).hexdigest() == want:
            if src != dst:
                shutil.copyfile(src, dst)
            print('C1 rest state OK (sha256 matches 75/26E1):', src, flush=True); return
    raise SystemExit('rest state not found; expected local_raw/EX-GC26D or EX-GC26E1/rest_B1_h0.2_L7.npy with sha ' + want)


def build():
    if os.name != 'nt':
        return
    dll = RAW / 'stencil75.dll'; src = SRC / 'exgc75_stencil.cpp'
    if dll.exists() and dll.stat().st_mtime >= src.stat().st_mtime:
        return
    cmd = f'cl /nologo /O2 /std:c++17 /LD /EHsc "{src}" /Fe:"{dll}" /Fo:"{RAW}\\\\"'
    if shutil.which('cl') is None:
        vsw = Path(os.environ.get('ProgramFiles(x86)', r'C:\Program Files (x86)')) / 'Microsoft Visual Studio/Installer/vswhere.exe'
        inst = subprocess.run([str(vsw), '-latest', '-products', '*', '-property', 'installationPath'], capture_output=True, text=True).stdout.strip()
        vc = Path(inst) / 'VC/Auxiliary/Build/vcvars64.bat'
        cmd = f'call "{vc}" >nul && ' + cmd
    subprocess.run(cmd, shell=True, check=True, cwd=RAW); print('kernel built:', dll, flush=True)


def check_kernel():
    """C2: new kernel at N = 1, beta = 0 equals the 26E1 NumPy reference acceleration (no 26E1 C++ build needed)."""
    sys.path.insert(0, str(SRC)); import numpy as np, exgc75 as X, exgc26e1 as e1
    X.load(); G, p, _ = X.rest(0.2); q, v = X.boost(G, p, 0.2)
    one = np.ones(p.shape[1:]); z1 = np.zeros_like(one); z3 = np.zeros((3,) + one.shape)
    a = X.accel(G, q, v, one, z1, z3, z3); _, _, a_ref = e1.numpy_ref(G, q, v, one, z1, 0.)
    err = float(abs((a - a_ref) * G.inner).max()); print('C2 kernel vs NumPy reference: max |da| = %.2e' % err, flush=True)
    assert err < 1e-9, err
    OUT.mkdir(parents=True, exist_ok=True); (OUT / 'pc_checks.json').write_text(json.dumps(dict(C2_accel_maxdiff=err), indent=1) + '\n')


def job(name):
    if (OUT / f'{name}.json').exists():
        print('skip', name, flush=True); return 0
    LOGS.mkdir(parents=True, exist_ok=True); t = time.time()
    with open(LOGS / f'{name}.log', 'w') as log:
        rc = subprocess.run([sys.executable, str(SRC / 'exgc76.py'), 'run', name], cwd=ROOT, env=ENV, stdout=log, stderr=subprocess.STDOUT).returncode
    print(name, 'rc', rc, f'{time.time() - t:.0f} s wall', flush=True); return rc


if __name__ == '__main__':
    rest_state(); build(); check_kernel()
    workers = int(os.environ.get('MODELG_WORKERS', '5'))
    print(f'starting {len(JOBS)} runs with {workers} workers; logs in {LOGS}', flush=True)
    with ThreadPoolExecutor(workers) as ex:
        rc = list(ex.map(job, JOBS))
    print('return codes', rc, flush=True)
    if all(r == 0 for r in rc):
        for s in ('exgc76_summary.py', 'exgc76_recompute.py'):
            subprocess.run([sys.executable, str(SRC / s)], cwd=ROOT, env=ENV, check=True)
