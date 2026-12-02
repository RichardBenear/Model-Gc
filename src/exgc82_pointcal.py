"""EX-GC82 post hoc (after P2 was seen): readout factor of the P2 exterior fit for a unit point charge on the same zero-wall
field box (16.2) and the same r = 5-10 window. Calibrates the wall effect the registered P2 ignored."""
import json, sys
from pathlib import Path
import numpy as np
sys.path.insert(0, str(Path(__file__).resolve().parent))
import exgc75 as X
ROOT = Path(__file__).resolve().parents[1]; out = {}
for h, L in ((0.15, 14.4), (0.2, 9.6)):
    G = X.ref.Grid(h, L); F = X.Fields(G, LF=16.2); q = np.zeros((G.n,) * 3); c = G.n // 2; q[c, c, c] = 1 / h ** 3
    k = 4 * np.pi * 0.0025; phi = X.poisson(F.embed(k * q), h, 0.0); N = np.sqrt(-0.5 / (-0.5 + phi))
    r = np.sqrt(sum(x * x for x in F.X)); sel = (r >= 5) & (r <= 10)
    out[f'{h:g}'] = float((4 * np.pi * r[sel] * (1 - N[sel]) / k).mean())
(ROOT / 'results/EX-GC82/pointcal.json').write_text(json.dumps(out, indent=1) + '\n'); print(out)
