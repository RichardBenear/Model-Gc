"""EX-GC72 runner for the PI's PC: statics in the main process, then the nine pair jobs in a process pool.
Workers from MODELG_WORKERS (default 2; at most 8 on the PI's PC). Resumable: a job whose JSON exists is skipped.
Usage (PowerShell, from the repo root):  $env:MODELG_WORKERS=8; $env:OMP_NUM_THREADS=1; python src/run_exgc72.py
EXPLORATORY. Our construction; not LaViolette's Model G and not Chain Theory."""
import os
for v in ("OMP_NUM_THREADS", "MKL_NUM_THREADS", "OPENBLAS_NUM_THREADS"):
    os.environ.setdefault(v, "1")
import subprocess, sys, time
from multiprocessing import Pool
from pathlib import Path

SRC = Path(__file__).resolve().parent; OUT = SRC.parent / "results" / "EX-GC72"
JOBS = ["f12_0", "f12_L4", "f12_L37", "f08_0", "f08_L4", "m10_0_dt05", "m10_L4_dt05", "m045_L47", "m10_L39"]   # longest first


def run(job):
    if (OUT / f"EX-GC72_{job}.json").exists():
        return job, "skipped", 0.0
    t0 = time.time(); log = open(OUT / f"partial_log_{job}.txt", "w")
    r = subprocess.run([sys.executable, str(SRC / "exgc72.py"), job], stdout=log, stderr=subprocess.STDOUT, cwd=SRC)
    return job, "ok" if r.returncode == 0 else f"FAILED ({r.returncode})", time.time() - t0


if __name__ == "__main__":
    OUT.mkdir(parents=True, exist_ok=True); w = min(int(os.environ.get("MODELG_WORKERS", "2")), 8)
    if not (OUT / "EX-GC72_statics.json").exists():
        subprocess.run([sys.executable, str(SRC / "exgc72.py"), "statics"], cwd=SRC, check=True)
    print(f"EX-GC72: {len(JOBS)} jobs on {w} workers", flush=True)
    with Pool(w) as p:
        for job, status, dt in p.imap_unordered(run, JOBS):
            print(f"  {job}: {status} ({dt:.0f} s)", flush=True)
    print("EX-GC72 done. Commit results/EX-GC72/*.json and push.")
