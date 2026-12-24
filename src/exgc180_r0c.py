"""EX-GC180 R0c (desk, committed records only): one positive-norm flavour on the 4D spacetime lattice of GC132
(construction A, no PV partners). k = 0 homogeneous coefficients (clock-clock NN, clock-scale Na, scale-scale aa,
normalised to the tensor yz k^2 coefficient a77) as in src/exgc179.py, per flavour and for partial PV ladders that
impose STr m^0 = 0, then m^0 = m^2 = 0, then m^0 = m^2 = m^4 = 0. EH: NN = 0, Na = 0, aa = -6. Gauge residual rho_g
from src/exgc132_stage0.py (0 = diffeomorphism-invariant). CVM, our construction.
python src/exgc180_r0c.py -> results/EX-GC180/EX-GC180_R0c.json"""
import sys, json
from pathlib import Path
sys.path.insert(0, 'src')
import numpy as np
import exgc132_score as S, exgc132_stage0 as S0
src = Path('src/exgc179.py').read_text().split('out = {}')[0].split('import exgc132_score as S, exgc132_stage0 as S0')[1]
exec(src)                                                     # Eh, LAPSE, SCALE, vN, va (same definitions as GC179)
W_FULL = S.weights()

def k0(s, L, w):
    S.weights = lambda: w
    b = S.kern('ax', s, L); a = b[np.ix_(S.SIG, S.SIG)]; n = a[7, 7]
    c = S.coeffs(s, L); rho = float(S0.gauge_residual(S.make_form(c))) if c is not None else None
    return dict(a77=float(n), NN=float(vN @ b @ vN / n), Na=float(vN @ b @ va / n), aa=float(va @ b @ va / n), rho_g=rho)

def ladder(ms, conds):
    A = np.array([[m ** e for m in ms[1:]] for e in conds]); b = -np.array([ms[0] ** e for e in conds])
    return [(ms[0], 1.0)] + list(zip(ms[1:], np.linalg.solve(A, b)))

out = dict(per_flavour={}, ladders={})
for s, L, base in ((1.0, 20, S.BASE), (1.0, 24, (0.1, 0.6)), (0.5, 28, (0.1, 0.3, 0.6))):
    for m0 in base: out['per_flavour'][f's{s}_L{L}_m{m0 * s:g}'] = k0(s, L, [(m0, 1.0)])
for name, ms, conds in (('STr m0=0', (0.1, 0.6), (0,)), ('STr m0=m2=0', (0.1, 0.3, 0.6), (0, 2)),
                        ('STr m0=m2=m4=0 (4 masses)', (0.1, 0.2, 0.4, 0.6), (0, 2, 4))):
    out['ladders'][name] = dict(weights=[[m, float(c)] for m, c in ladder(ms, conds)], **k0(1.0, 20, ladder(ms, conds)))
out['ladders']['design A (GC132/179)'] = k0(1.0, 20, W_FULL)
Path('results/EX-GC180/EX-GC180_R0c.json').write_text(json.dumps(out, indent=1) + '\n'); print(json.dumps(out, indent=1))
