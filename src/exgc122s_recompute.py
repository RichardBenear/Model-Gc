"""EX-GC122 Stage 1a3 separate recompute: align9 + grid fit on the full run and on each half,
tau from N0 (identity). Raw records only."""
import glob, json, os, sys
import numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from exgc122_recompute import align9, gridfit  # noqa: E402
D = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "results", "EX-GC122", "stage1a3")
out = {}
for fn in sorted(glob.glob(os.path.join(D, "run_*.json"))):
    r = json.load(open(fn)); nb = r["nbar"]
    idx = [i for i, n in enumerate(r["N3"]) if abs(n - nb) <= 0.02 * nb]
    P = np.array([align9(r["prof"][i]) for i in idx]); h = len(idx) // 2
    f, f1, f2 = gridfit(P.mean(0)), gridfit(P[:h].mean(0)), gridfit(P[h:].mean(0))
    tau = np.mean([(r["N3"][i] - 4 * (r["N0"][i] - 2 * r["T"])) / r["N3"][i] for i in idx])
    k = os.path.basename(fn)[4:-9]
    out[k] = dict(tau=float(tau), fit=f, w_halves=[f1["w"], f2["w"]])
    print(k, "tau %.3f rms %.3f w %.2f halves %.2f/%.2f" % (tau, f["rms"], f["w"], f1["w"], f2["w"]))
json.dump(out, open(os.path.join(D, "recompute.json"), "w"), indent=1)
