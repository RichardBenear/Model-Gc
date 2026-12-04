"""EX-GC107 recompute (separate path): Pauli-Villars weights solved from two channel uniforms ([100] + and [100] x)
instead of the invariant shortcut, then speeds from raw records. Shared: the raw records only.
-> results/EX-GC107/EX-GC107_recompute.json. Our construction; not LaViolette's Model G and not Chain Theory."""
import json
from pathlib import Path
import numpy as np
ROOT = Path(__file__).resolve().parents[1]; OUT = ROOT / 'results/EX-GC107'
R = {(r['m'], r['L'], r['a'], r['b']): r for r in (json.loads(p.read_text()) for p in (OUT / 'records').glob('ch_*.json'))}
out = {}
for nm, regs in (('R1', (1.0, 2.0)), ('R2', (1.5, 2.5))):
    U = lambda m, ch: R[(m, 12) + ch]['uniform']['Pi']
    A = np.array([[U(M, ('100', 'p')) for M in regs], [U(M, ('100', 'x')) for M in regs]]); c = np.linalg.solve(A, -np.array([U(0.5, ('100', 'p')), U(0.5, ('100', 'x'))]))
    w = {0.5: 1.0, regs[0]: c[0], regs[1]: c[1]}
    for ch in (('111', 'x'), ('110', 'p'), ('110', 'x')):
        sp = {}
        for sch in ('centre', 'smooth'):
            T = sum(cc * (R[(m, 12) + ch][sch]['temporal']['Pi'] - U(m, ch)) for m, cc in w.items()); S = sum(cc * (R[(m, 12) + ch][sch]['spatial']['Pi'] - U(m, ch)) for m, cc in w.items())
            sp[sch] = float(np.sqrt(S / T))
        out[f'{nm}_{"_".join(ch)}'] = dict(weights=[float(x) for x in c], residual_uniform=float(sum(cc * U(m, ch) for m, cc in w.items())), **sp)
(OUT / 'EX-GC107_recompute.json').write_text(json.dumps(out, indent=1) + '\n'); print(json.dumps(out, indent=1))
