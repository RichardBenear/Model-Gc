"""EX-GC101 Stage B (exploratory): gauge-bound quantum meson, 1+1D lattice Schwinger model (Kogut-Susskind staggered,
open boundaries, Gauss's law eliminated, theta = 0, g = 1), exact diagonalisation in the zero-charge sector.
  H = T + Mm + W,  T = (1/2a) sum (c+_n c_{n+1} + h.c.),  Mm = m sum (-1)^n n_n,  W = (g^2 a / 2) sum_l L_l^2,
  L_l = sum_{n<=l} [n_n - (1 - (-1)^n)/2]   (integer flux on link l; L_{Ns-1} = 0 in the zero-charge sector).
Uniform lapse N: H(N) = N^2 T + N Mm + N^c W, c = 0 (U-geometric = covariant), 1, 2 (GC99 literal). Active charge of the
meson (first excited state) relative to the vacuum: Q_c = d(E1 - E0)/dN = (2T + Mm + cW)_1 - (...)_0 (Hellmann-Feynman).
Plan: spec/EX-GC101_plan.md. Our construction; not LaViolette's Model G and not Chain Theory.
  python src/exgc101.py dev | run
"""
import os
for k in ('OMP_NUM_THREADS', 'OPENBLAS_NUM_THREADS', 'MKL_NUM_THREADS'):
    os.environ[k] = '1'
import json, platform, sys, time
from itertools import combinations
from pathlib import Path
import numpy as np, scipy
import scipy.sparse as sps
from scipy.sparse.linalg import eigsh

ROOT = Path(__file__).resolve().parents[1]; OUT = ROOT / 'results/EX-GC101'; REC = OUT / 'records'
GG = 1.0; MS = (0.1, 0.3, 1.0); LS = (6.0, 8.0, 10.0); CS = (0, 1, 2)


def meta():
    return dict(platform=platform.platform(), python=platform.python_version(), numpy=np.__version__, scipy=scipy.__version__)


class Chain:
    """Fixed-Ns operators T (a = 1), Mm (m = 1) and F = sum_l L_l^2 (so W = (g^2 a/2) F, T(a) = T/a, Mm(m) = m Mm)."""
    def __init__(self, Ns):
        self.Ns = Ns; states = np.array([sum(1 << i for i in c) for c in combinations(range(Ns), Ns // 2)], dtype=np.int64)
        states.sort(); self.states = states; self.D = len(states); idx = {int(s): i for i, s in enumerate(states)}
        occ = ((states[:, None] >> np.arange(Ns)[None, :]) & 1).astype(np.int64)
        bg = np.array([(1 - (-1) ** n) // 2 for n in range(Ns)]); q = occ - bg; Lf = np.cumsum(q, axis=1)[:, :-1]
        self.Mm = sps.diags((occ * np.array([(-1) ** n for n in range(Ns)])).sum(1).astype(float))
        self.F = sps.diags((Lf ** 2).sum(1).astype(float))
        rows, cols = [], []
        lookup = np.searchsorted
        for n in range(Ns - 1):
            m = (occ[:, n] == 1) & (occ[:, n + 1] == 0)            # c+_{n+1} c_n : move n -> n+1
            src = np.flatnonzero(m); dst = states[src] ^ ((1 << n) | (1 << (n + 1)))
            j = lookup(states, dst); rows += [j, src]; cols += [src, j]
        r = np.concatenate(rows); c = np.concatenate(cols)
        self.T = sps.csr_matrix((np.full(len(r), 0.5), (r, c)), shape=(self.D, self.D))

    def H(self, a, m, lam=(1.0, 1.0, 1.0), shift=False):
        H = (lam[0] / a) * self.T + (lam[1] * m) * self.Mm + (lam[2] * GG ** 2 * a / 2) * self.F
        if shift:                     # reading only: improved staggered mass m - g^2 a/8, carried with the flux-energy weight
            H = H - (lam[2] * GG ** 2 * a / 8) * self.Mm
        return H

    def low(self, a, m, lam=(1.0, 1.0, 1.0), k=2, shift=False):
        H = self.H(a, m, lam, shift).tocsr(); w, v = eigsh(H, k=k, which='SA', tol=1e-13, ncv=40)
        o = np.argsort(w); w, v = w[o], v[:, o]; res = [float(np.linalg.norm(H @ v[:, i] - w[i] * v[:, i])) for i in range(k)]
        return w, v, res


def case(ch, a, m, checks=True, shift=False):
    w, v, res = ch.low(a, m, shift=shift)
    ev = lambda op, i: float(v[:, i] @ (op @ v[:, i]))
    P = {}
    for i, tag in ((0, 'vac'), (1, 'meson')):
        Wv = GG ** 2 * a / 2 * ev(ch.F, i) - (GG ** 2 * a / 8 * ev(ch.Mm, i) if shift else 0.0)
        P[tag] = dict(E=float(w[i]), T=ev(ch.T, i) / a, Mm=m * ev(ch.Mm, i), W=Wv, res=res[i])
    rel = {k: P['meson'][k] - P['vac'][k] for k in ('E', 'T', 'Mm', 'W')}
    Q = {f'c{c}': 2 * rel['T'] + rel['Mm'] + c * rel['W'] for c in CS}
    r = dict(a=a, m=m, Ns=ch.Ns, L=ch.Ns * a, D=ch.D, shift=shift, parts=P, rel=rel, Q=Q)
    if checks:   # Hellmann-Feynman by finite difference in a uniform N, and the exact scaling identity Q0 = E - a dE/da
        d = 1e-4; fd = {}
        for c in CS:
            Ep = ch.low(a, m, ((1 + d) ** 2, 1 + d, (1 + d) ** c), shift=shift)[0]; Em = ch.low(a, m, ((1 - d) ** 2, 1 - d, (1 - d) ** c), shift=shift)[0]
            fd[f'c{c}'] = float(((Ep[1] - Ep[0]) - (Em[1] - Em[0])) / (2 * d))
        Ea = [ch.low(a * (1 + s_ * d), m, shift=shift)[0] for s_ in (1, -1)]; dEda = ((Ea[0][1] - Ea[0][0]) - (Ea[1][1] - Ea[1][0])) / (2 * d * a)
        r.update(Q_fd=fd, a_dEda=float(a * dEda), scaling_identity=float(Q['c0'] - (rel['E'] - a * dEda)))
    return r


NSS = (12, 14, 16, 18, 20, 22)


def run():
    REC.mkdir(parents=True, exist_ok=True); used = sum(json.loads(p.read_text())['cpu_s'] for p in REC.glob('*.json'))
    for Ns in NSS:
        f = REC / f'chain_Ns{Ns}.json'
        if f.exists(): continue
        t0 = time.process_time(); ch = Chain(Ns); out = []
        for L in LS:
            for m in MS:
                for sh in (False, True):
                    r = case(ch, L / Ns, m, checks=(Ns <= 18), shift=sh); out.append(r)
                    if not sh:
                        print('Ns %d L %g m %g E %.6f T %.5f Mm %.5f W %.5f Q0/E %.5f Q2/E %.5f' % (Ns, L, m, r['rel']['E'], r['rel']['T'], r['rel']['Mm'],
                              r['rel']['W'], r['Q']['c0'] / r['rel']['E'], r['Q']['c2'] / r['rel']['E']), flush=True)
        cpu = time.process_time() - t0; used += cpu
        f.write_text(json.dumps(dict(Ns=Ns, cases=out, cpu_s=cpu, meta=meta()), indent=1) + '\n'); print('Ns', Ns, 'cpu %.0f s, total cpu-h %.3f' % (cpu, used / 3600), flush=True)
        if used > 0.9 * 3600: print('IN-RUN STOP'); return


def dev():
    for Ns in (8, 12, 16):
        ch = Chain(Ns)
        for m in MS:
            a = 6.0 / Ns; t0 = time.process_time(); r = case(ch, a, m)
            print(Ns, m, 'a %.3f E %.5f T %.4f Mm %.4f W %.4f Q0/E %.5f Q2/E %.4f hf-fd %.1e scal %.1e res %.1e cpu %.1f' % (
                a, r['rel']['E'], r['rel']['T'], r['rel']['Mm'], r['rel']['W'], r['Q']['c0'] / r['rel']['E'], r['Q']['c2'] / r['rel']['E'],
                max(abs(r['Q'][k] - r['Q_fd'][k]) / abs(r['Q'][k]) for k in r['Q']), r['scaling_identity'] / r['rel']['E'],
                max(r['parts'][t]['res'] for t in r['parts']), time.process_time() - t0), flush=True)


if __name__ == '__main__':
    {'dev': dev, 'run': run}[sys.argv[1]]()
