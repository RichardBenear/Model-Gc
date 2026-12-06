"""EX-GC122 Stage 1a2 separate recompute (EXPLORATORY; CVM, our construction).
tau from N0 via the identity N22 = N3 - 4 (N0 - 2T) (scorer uses N31 = sum of N2(t)),
crossings by the same interpolation written out independently, and profiles aligned by the
heaviest 9-slice window (exgc122_recompute.align9, gridfit). Raw records only."""
import glob, json, os, sys
import numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from exgc122_recompute import align9, gridfit  # noqa: E402
D = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "results", "EX-GC122", "stage1a2")
SCAN = [5.0, 5.5, 6.0, 6.25, 6.5, 6.75, 7.0]
R = {}
for fn in glob.glob(os.path.join(D, "run_*.json")):
    r = json.load(open(fn)); nb = r["nbar"]
    idx = [i for i, n in enumerate(r["N3"]) if abs(n - nb) <= 0.02 * nb]
    tau = np.mean([(r["N3"][i] - 4 * (r["N0"][i] - 2 * r["T"])) / r["N3"][i] for i in idx])
    m = np.mean([align9(r["prof"][i]) for i in idx], 0)
    R[(r["k0"], nb, r["start"])] = dict(tau=float(tau), fit=gridfit(m))
out = {}
for st in ("ext", "dec"):
    ts = [R[(k, 16000, st)]["tau"] for k in SCAN]
    c = None
    for i in range(len(SCAN) - 1):
        if ts[i] >= 0.1 > ts[i + 1]:
            c = SCAN[i] + (SCAN[i + 1] - SCAN[i]) * (ts[i] - 0.1) / (ts[i] - ts[i + 1])
    out[st] = dict(tau=ts, crossing=c)
    print(st, "crossing %.3f" % c, [round(t, 4) for t in ts])
vols = [8000, 16000, 32000, 64000]
lN = np.log(vols)
print("H4 slopes w %.3f A %.3f" % (np.polyfit(lN, np.log([R[(5.0, n, 'ext')]["fit"]["w"] for n in vols]), 1)[0],
                                   np.polyfit(lN, np.log([R[(5.0, n, 'ext')]["fit"]["A"] for n in vols]), 1)[0]))
print("H3 rms recompute %.3f" % R[(5.0, 16000, "ext")]["fit"]["rms"])
out["runs"] = {f"k{k[0]:.2f}_N{k[1]}_{k[2]}": v for k, v in R.items()}
json.dump(out, open(os.path.join(D, "recompute.json"), "w"), indent=1)
