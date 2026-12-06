"""EX-GC122 Stage 1a3 driver: exgc122r_run with the 1a3 job list (EXPLORATORY; CVM, our construction).
Plan: spec/EX-GC122_stage1a3_plan.md. Usage: MODELG_WORKERS=4 python src/exgc122s_run.py"""
import json, os, sys, time
from multiprocessing import Pool
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import exgc122r_run as R  # noqa: E402
R.OUT = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "results", "EX-GC122", "stage1a3")
R.K3GUESS.update({3.5: 1.6, 4.0: 1.68})
R.STOP_CORE_H = 1.4
JOBS = [(4.0, 32000, "ext"), (3.5, 16000, "ext"), (4.0, 16000, "ext"), (4.0, 8000, "ext")]

if __name__ == "__main__":
    os.makedirs(R.OUT, exist_ok=True)
    nw = int(os.environ.get("MODELG_WORKERS", "4"))
    t0 = time.time()
    with Pool(nw) as p:
        res = p.map(R.job, JOBS)
    led = dict(wall_s=time.time() - t0, workers=nw, done=res, core_h_sum_jobs=sum(w for _, w in res) / 3600)
    json.dump(led, open(os.path.join(R.OUT, "ledger.json"), "w"), indent=1)
    print(led)
