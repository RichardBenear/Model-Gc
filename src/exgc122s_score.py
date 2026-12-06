"""EX-GC122 Stage 1a3 scorer (frozen rules of spec/EX-GC122_stage1a3_plan.md)."""
import glob, json, os, sys
import numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from exgc122r_score import summarise, stationary  # noqa: E402
D = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "results", "EX-GC122", "stage1a3")
R = {}
for fn in glob.glob(os.path.join(D, "run_*.json")):
    r = json.load(open(fn))
    R[(r["k0"], r["nbar"])] = summarise(r)
sc = {}
g1 = {}
for k0 in (3.5, 4.0):
    s = R[(k0, 16000)]
    g1[str(k0)] = dict(rms=s["fit"]["rms"], stalk=s["stalk"], S=stationary(s), tau=s["tau"])
sc["G1"] = dict(runs=g1, passed=(all(v["rms"] < 0.05 and v["stalk"] >= 10 for v in g1.values())
                                 if all(v["S"] for v in g1.values()) else None))
vols = [8000, 16000, 32000]
ss = [R[(4.0, n)] for n in vols]
lN = np.log(vols)
sw = float(np.polyfit(lN, np.log([s["fit"]["w"] for s in ss]), 1)[0])
sa = float(np.polyfit(lN, np.log([s["fit"]["A"] for s in ss]), 1)[0])
st = [stationary(s) for s in ss]
sc["G2"] = dict(w_slope=sw, A_slope=sa, S=st,
                passed=(bool(0.29 <= sw <= 0.39 and 0.59 <= sa <= 0.73) if all(st) else None))
sc["C1"] = dict(passed=all(not v["c1_fails"] for v in R.values()))
out = dict(runs={f"k{k[0]:.2f}_N{k[1]}": v for k, v in sorted(R.items())}, scores=sc)
json.dump(out, open(os.path.join(D, "score.json"), "w"), indent=1)
for k, v in sc.items():
    print(k, v)
