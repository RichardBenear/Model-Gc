"""EX-GC105 S1(a) and S1(c): Stage 2 rule F block route against GC104's Bloch engine at L = 16, and the W mass matrix
positivity / normalisation -> results/EX-GC105/checks.json. Our construction; not LaViolette's Model G."""
import json, sys
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parent))
import exgc104 as X, exgc105 as G
OUT = Path(__file__).resolve().parents[1] / 'results/EX-GC105'; c = G.checks(); worst = 0.0; rows = {}
for m in G.MS:
    for tk in ('p', 'x'):
        for j in range(4):
            b = X.respA(m, G.LB, X.qvec(G.LB, (1, 0, 0), j, 3), [X.tolist(X.tt_basis((1, 0, 0), 3)[tk])])['Pi'][0][0]
            r = json.loads((OUT / f'records/S2_F_m{m:g}_{tk}_j{j}.json').read_text())['Pi']; rows[f'{m:g}_{tk}_{j}'] = [r, b]; worst = max(worst, abs(r / b - 1))
c['S1a'] = dict(max_rel=worst, rows=rows)
(OUT / 'checks.json').write_text(json.dumps(c, indent=1) + '\n'); print(json.dumps(c, indent=1))
