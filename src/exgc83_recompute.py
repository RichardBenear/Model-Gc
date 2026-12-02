"""EX-GC83 C6: separate recomputation of R1-R5 from the saved snapshot sums (own loops, own quadrature)."""
import json
from pathlib import Path
ROOT = Path(__file__).resolve().parents[1]; OUT = ROOT / 'results/EX-GC83'
res = {}
for h in ('0.2', '0.15'):
    for s in 'cdr':
        S = json.loads((OUT / f'run_h{h}_{s}.json').read_text())['snaps']; E = S[0]['E']
        for ap in ('box', 'r4', 'r6'):
            integ = 0.; intF = 0.
            for a, b in zip(S[:-1], S[1:]):
                dt = b['t'] - a['t']
                integ += dt * ((a[ap]['S'] + a[ap]['K'] - a[ap]['B']) + (b[ap]['S'] + b[ap]['K'] - b[ap]['B'])) / 2
                intF += dt * (a[ap]['F'] + b[ap]['F']) / 2
            res[f'{h}_{s}_{ap}'] = dict(mismatch=(S[-1][ap]['D'] - S[0][ap]['D'] - integ - intF) / E,
                                        F0=S[0][ap]['F'] / E, S0=S[0][ap]['S'] / E, dF=(S[-1][ap]['F'] - S[0][ap]['F']) / E)
(OUT / 'recompute.json').write_text(json.dumps(res, indent=1) + '\n'); print(json.dumps(res, indent=1))
