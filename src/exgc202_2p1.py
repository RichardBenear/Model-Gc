"""EX-GC202 amendment 1: the cell-volume factor in 2+1.  Same split as in 4D, det K = (cell volumes) x det(D + m), for the network of EX-GC140 / EX-GC201, with the
original construction (exgc139.Curved), exact dense determinants and a small amplitude.  python src/exgc202_2p1.py <network>   (box 8^3, wave n = 1)"""
import json, sys, time
import exgc202                                                     # sets the thread variables first
from exgc202 import N, B, Path, np, _slow
N.logmap = _slow; L = 8.0; E = 5e-3; CO = [(.6, 1.), (.6, .5)]; s = int(sys.argv[1]); t0 = time.process_time(); rng = np.random.default_rng(np.random.SeedSequence([20261226, 2021, s])); Y = rng.random((rng.poisson(L ** 3), 3)) * L
class R3(B.Metric):
    def __init__(self, k, e, q): super().__init__(k, eps=e, n=1, L=L, d=3); self.q = q
    def g(self, X): X = np.atleast_2d(X).copy(); X[:, 2] -= self.q; return super().g(X)
def met(c, e):
    if c == 'uni': a = np.sqrt(1 + e * e); return B.Metric('const', L=L, d=3, M=np.array([[a, e, 0], [e, a, 0], [0, 0, 1.]]))
    return R3(c[:-4], e, L / 4 if c.endswith('_sin') else 0.)
def F(c, e):
    M = met(c, e); C = N.Curved(M.remap(Y), M, L); assert not C.incomplete; return np.array([np.linalg.slogdet(C.operator(m, r).toarray())[1] for m, r in CO] + [2 * np.log(C.V).sum()])
F0 = F('tt1_cos', 0.); D = {c: ((F(c, E) + F(c, -E) - 2 * F0) / E ** 2).tolist() for c in ('uni', 'tt1_cos', 'tt1_sin', 'conf1_cos', 'conf1_sin')}
r = dict(s=s, N=len(Y), columns=['lndetK r=1', 'lndetK r=.5', '2 sum lnV'], d2=D, cpu_s=time.process_time() - t0); p = Path(__file__).resolve().parents[1] / 'results/EX-GC202/records_2p1'; p.mkdir(exist_ok=True); (p / f's{s:02d}.json').write_text(json.dumps(r) + '\n'); print(s, len(Y), 'cpu %.0f' % r['cpu_s'])
