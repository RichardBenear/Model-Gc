"""EX-GC73 checks C2 (padding 4n vs 3n) and C3 (force sample step 0.25 vs 0.5) for f12 CONT -> results/EX-GC73/EX-GC73_C2.json /
_C3.json. EXPLORATORY. Our construction; not LaViolette's Model G and not Chain Theory."""
import json, sys, time
import exgc73 as X
job = sys.argv[1]; t0 = time.time()
if job == "C2":
    X.PAD = 4; X.Kernel.__init__.__defaults__ = (4,); r = X.predict("f12", "CONT")
else:
    r = X.predict("f12", "CONT", dt=0.25)
r["_meta"] = dict(wall_s=time.time() - t0); (X.OUT / f"EX-GC73_{job}.json").write_text(json.dumps(r, indent=1, default=float))
