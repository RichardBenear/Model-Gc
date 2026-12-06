"""EX-GC122 Stage 1a4 scorer (frozen rules of spec/EX-GC122_stage1a4_plan.md; seed A scored, seed B reported).
Uses whatever measurement a record holds (N32000 A stopped at 90k of 100k sweeps; disclosed in the note)."""
import glob, json, os, sys
import numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from exgc122r_score import summarise, stationary  # noqa: E402
D = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "results", "EX-GC122", "stage1a4")
R = {}
for fn in glob.glob(os.path.join(D, "run_*.json")):
    r = json.load(open(fn))
    s = summarise(r)
    s["complete"] = r["complete"]; s["meas_sweeps"] = r["sweeps"]["done"]
    R[(r["nbar"], r["seed_label"])] = s
sc = {}
a = R[(16000, "A")]
sc["G1"] = dict(rms=a["fit"]["rms"], stalk=a["stalk"], S=stationary(a),
                passed=(bool(a["fit"]["rms"] < 0.05 and a["stalk"] >= 10) if stationary(a) else None))
vols = [8000, 16000, 32000]
ss = [R[(n, "A")] for n in vols]
lN = np.log(vols)
sw = float(np.polyfit(lN, np.log([s["fit"]["w"] for s in ss]), 1)[0])
sa = float(np.polyfit(lN, np.log([s["fit"]["A"] for s in ss]), 1)[0])
st = [stationary(s) for s in ss]
sc["G2"] = dict(w_slope=sw, A_slope=sa, S=st, passed=(bool(0.29 <= sw <= 0.39 and 0.59 <= sa <= 0.73) if all(st) else None))
sc["R_seeds"] = {str(n): dict(w=[R[(n, x)]["fit"]["w"] for x in "AB"], A=[R[(n, x)]["fit"]["A"] for x in "AB"],
                              rms=[R[(n, x)]["fit"]["rms"] for x in "AB"], S=[stationary(R[(n, x)]) for x in "AB"])
                 for n in (8000, 16000)}
sc["C1"] = dict(passed=all(not v["c1_fails"] for v in R.values()))
json.dump(dict(runs={f"N{k[0]}_{k[1]}": v for k, v in sorted(R.items())}, scores=sc),
          open(os.path.join(D, "score.json"), "w"), indent=1)
for k, v in sc.items():
    print(k, v)
for k, v in sorted(R.items()):
    print(k, "tau %.3f w %.2f halves %.2f/%.2f rms %.3f stalk %d tauint %.1f" % (v["tau"], v["fit"]["w"], v["fit_h1"]["w"], v["fit_h2"]["w"], v["fit"]["rms"], v["stalk"], v["tau_int_samples"]))
    print("   ", [round(x) for x in v["mean_profile"]])
