"""EX-GC190 separate recompute: d^2 coefficient of ln C(n, (n+d)/2) from the exact second difference at d = 0
(no fit; k -> k +- 1 means d -> d +- 2): coef = [ln C(n,k+1) - 2 ln C(n,k) + ln C(n,k-1)] / 8 = ln(k/(k+1)) / 4 at k = n/2,
compared with -1/(2n); F3 ratio from exact integers.  python src/exgc190_recompute.py"""
import json
from math import comb, log
from pathlib import Path
out = dict(C=[dict(n=n, coef_d2=log((n // 2) / (n // 2 + 1)) / 4, ratio=log((n // 2) / (n // 2 + 1)) / 4 * (-2 * n)) for n in (40, 80, 160, 320, 640)],
           F3_ratio=comb(40, 20) / comb(40, 25))
Path('results/EX-GC190/EX-GC190_recompute.json').write_text(json.dumps(out, indent=1)); print(json.dumps(out, indent=1))
