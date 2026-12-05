"""EX-GC115 (exploratory): direct real-frequency check of the CVM tensor kernel (GC114's ghost), no fits.
The GC108/GC114 Euclidean response Pi(Q) (exgc108.respEw, Whitney, mapped grid a = 0.9, tensor INV['xy'], momentum
along Euclidean time) is evaluated at imaginary external momentum Q = i*omega. Two changes make that legal:
 1. Contour shift: internal momenta are p - Q/2 and p + Q/2 (p real, on the same mapped grid), so for omega < 2E the
    energy poles of both propagators stay off the integration contour (periodic integrand, analytic strip).
 2. Analytic adjoint: every '^+' in respEw is a conjugate transpose of a matrix built from analytic functions of the
    momenta; its continuation is adj(O(conj p, conj q)). We build all pieces at (p, q) and at (conj p, conj q).
At real Q with shift 0 this is respEw exactly. Plan: spec/EX-GC115_plan.md. CVM, our construction.
  python src/exgc115.py dev | run [stop_h]
"""
import os
for k in ('OMP_NUM_THREADS', 'OPENBLAS_NUM_THREADS', 'MKL_NUM_THREADS'):
    os.environ[k] = '1'
import json, sys, time
from multiprocessing import Pool
from pathlib import Path
import numpy as np
sys.path.insert(0, str(Path(__file__).resolve().parent))
import exgc104 as X, exgc106 as Y, exgc108 as Z
ROOT = Path(__file__).resolve().parents[1]; OUT = ROOT / 'results/EX-GC115'
A_MAP = 0.9


def Bgen_c(rule, D, p, t, Gm):
    """exgc106.Bgen without the cast of t to float (complex transfers allowed); identical for real t."""
    T = Y.types(D, rule); n = T.shape[0]; t = np.asarray(t, complex); pt = p + t
    e_a = np.exp(-1j * pt); e_b = np.exp(1j * p); e_t = np.exp(-1j * t)[None, :]
    F = np.stack([np.ones_like(e_a), (1 + e_a) / 2, (1 + e_b) / 2, (1 + e_t) / 3 + (e_b + e_a) / 6, (1 + e_t) / 2 + 0 * e_a, (1 + e_a) * (1 + e_b) / 4], 1)
    Tc = np.where(T < 0, 0, T); B = np.ones((len(p), n, n), complex)
    for i in range(D): B *= F[:, Tc[:, :, i], i]
    mask = (T[:, :, 0] >= 0) * np.asarray(Gm)
    return B * mask[None] * np.exp(0.5j * t.sum())


def respC(m, L, q, e=X.INV['xy'], a=A_MAP, shift=True, rule='W'):
    """Pi(q) per site for complex q (D = 4). shift: internal momenta p -/+ q/2. Returns complex Pi."""
    D = 4; S = X.lat(D); q = np.asarray(q, complex); zero = not np.any(q); N = L ** D; I = np.eye(S['n']); G1, G2 = X.gf(D, e)
    old = Y.Bgen; Y.Bgen = Bgen_c; tot = 0j
    try:
        for lo in range(0, N, Y.CHUNK):
            p, w = Z.mgrid(L, D, lo, min(N, lo + Y.CHUNK), a); p = p - (q / 2 if shift and not zero else 0); pc = np.conj(p)
            S0, fo, Spp = Y.pieces(rule, D, p, q, G1, G2, zero); S0c, foc, Sppc = Y.pieces(rule, D, pc, np.conj(q), G1, G2, zero)
            Gp = w[:, None, None] * (m * I - (S0 - X.adj(S0c))) / (Y.Ehat2(rule, p) + m * m)[:, None, None]
            tot += -X.tr2(Gp, Spp - X.adj(Sppc))
            for (S1, Sb, pt, rt), (S1c, Sbc, ptc, rtc) in zip(fo.values(), foc.values()):
                S0t = rt[:, :, None] * X.dmat(S, pt) / rt[:, None, :]; S0tc = rtc[:, :, None] * X.dmat(S, ptc) / rtc[:, None, :]
                Gt = (m * I - (S0t - X.adj(S0tc))) / (Y.Ehat2(rule, pt) + m * m)[:, None, None]
                tot += 0.5 * 2 * X.tr2(Gp @ (Sb - X.adj(S1c)), Gt @ (S1 - X.adj(Sbc)))
    finally:
        Y.Bgen = old
    return complex(tot / (N if zero else N / 2))


if __name__ == '__main__' and sys.argv[1] == 'dev':
    m = float(sys.argv[2]) if len(sys.argv) > 2 else 0.1; L = int(sys.argv[3]) if len(sys.argv) > 3 else 12
    for Q in (0.05,):
        t0 = time.process_time(); r0 = Z.respEw('W', m, L, np.array([0, 0, 0, Q]), X.INV['xy'], A_MAP)['Pi']; t1 = time.process_time()
        a = respC(m, L, [0, 0, 0, Q], shift=False); t2 = time.process_time(); b = respC(m, L, [0, 0, 0, Q], shift=True)
        print('real Q', Q, 'respEw', r0, 'noshift', a, 'shift', b, 'cpu', t1 - t0, t2 - t1, flush=True)
