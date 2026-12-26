"""EX-GC202 gate G1: on a small box (4,4,8,4) the engine against (a) the ORIGINAL full construction exgc139.Curved with its own geodesic code, and (b) exact dense
determinants by finite differences at a larger amplitude, for both ripples and both Wilson strengths.  python src/exgc202_gate.py tt1_cos1"""
import json, sys
import numpy as np
from exgc202 import N, _slow, CH, metric, sample, fast_logmap, Path
Lb = np.array([4., 4., 8., 4.]); CO = [(.6, 1.), (.6, .5)]; E = 5e-3; ch = sys.argv[1]; Y = np.random.default_rng(202000001).random((512, 4)) * Lb
class Box(np.ndarray): pass
def full(e):
    N.logmap = _slow
    M = metric(ch, e, 8.0)
    T = N.GammaTable; N.GammaTable = lambda met, L, **k: T(met, 8.0, **k)
    try: C = N.Curved(M.remap(Y), M, Lb)
    finally: N.GammaTable = T
    N.logmap = fast_logmap; return [np.linalg.slogdet(C.operator(m, r).toarray())[1] for m, r in CO] + [4 * np.log(C.V).sum()]
F = [np.array(full(e)) for e in (E, 0.0, -E)]; ex = (F[0] + F[2] - 2 * F[1]) / E ** 2
s = [sample(Lb, 7 + q, CO, [ch], Y=Y)['ch'][ch] for q in range(3)]; est = np.array([q['d2_lndetK'] + [q['d2_4lnV']] for q in s])
r = dict(channel=ch, exact_original_code=ex.tolist(), engine=est.tolist(), rel=(est.mean(0) / ex - 1).tolist()); print(json.dumps(r))
p = Path(__file__).resolve().parents[1] / 'results/EX-GC202'; p.mkdir(exist_ok=True); (p / f'gate_{ch}.json').write_text(json.dumps(r, indent=1))
