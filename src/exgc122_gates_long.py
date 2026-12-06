"""EX-GC122 gate C2, longer run (40 chains x 2e6 moves, seeds 9000..9039), same statistic
as exgc122_gates.py. Written after the 1e7-move run narrowly missed one bound (see
spec/EX-GC122_stage1a_prerun.md). Output: results/EX-GC122/gates_long.json."""
import json
import os
import sys
from multiprocessing import Pool

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import exgc122_gates as G  # noqa: E402

G.NMOV = 2_000_000

if __name__ == "__main__":
    with Pool(int(os.environ.get("MODELG_WORKERS", "4"))) as p:
        res = p.map(G.chain, [9000 + s for s in range(40)])
    an = G.analyse(res)
    fn = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "results", "EX-GC122", "gates_long.json")
    json.dump(an, open(fn, "w"), default=list)
    for k in ("26/62", "23/32", "flux"):
        a = an[k]
        print(k, a["dof"], round(a["chi2"], 1), round(a["bound"], 1), round(a["maxabsz"], 2), a["passed"])
