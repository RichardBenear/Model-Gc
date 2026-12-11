"""EX-GC135 engine (exploratory, development): the CVM vacuum response at COMPLEX external momentum, i.e. real
frequency, by analytic continuation of exgc117.respB (Whitney, mapped grid a 0.9, GC126 consistent spinor vertex).

Two changes from respB, both exact for real momentum:
 1. Every adjoint X^dag(p) of a momentum-dependent block is replaced by its analytic continuation
    conj(X(conj p))^T, so the integrand is analytic in the external momentum q.
 2. Optional symmetric routing: the transfer-t contribution is integrated over loop momenta p - t/2 (a contour shift of
    a periodic analytic integrand). With Euclidean q4 = -i omega the propagator poles then stay off the contour until
    omega reaches the pair threshold 2 m, so the plain quadrature IS the continuation below threshold.
The zero-transfer seagull (M2) piece does not depend on q and is evaluated on the unshifted grid, as in respB.
CVM, our construction.
  python src/exgc135.py dev
"""
import os
for k in ('OMP_NUM_THREADS', 'OPENBLAS_NUM_THREADS', 'MKL_NUM_THREADS'):
    os.environ[k] = '1'
import json, sys, time
from pathlib import Path
import numpy as np
sys.path.insert(0, str(Path(__file__).resolve().parent))
import exgc104 as X, exgc106 as Y, exgc108 as Z, exgc116 as G, exgc117 as H, exgc126 as P
G.VR = P.VRp
ROOT = Path(__file__).resolve().parents[1]; OUT = ROOT / 'results/EX-GC135'
A_MAP = 0.9; CH = 1 << 10


def Bgen_c(rule, D, p, t, Gm):
    """Y.Bgen with complex t allowed (Y.Bgen casts t to float)."""
    T = Y.types(D, rule); n = T.shape[0]; t = np.asarray(t, complex); pt = p + t
    e_a = np.exp(-1j * pt); e_b = np.exp(1j * p); e_t = np.exp(-1j * t)[None, :]
    F = np.stack([np.ones_like(e_a), (1 + e_a) / 2, (1 + e_b) / 2, (1 + e_t) / 3 + (e_b + e_a) / 6, (1 + e_t) / 2 + 0 * e_a, (1 + e_a) * (1 + e_b) / 4], 1)
    Tc = np.where(T < 0, 0, T); B = np.ones((len(p), n, n), complex)
    for i in range(D): B *= F[:, Tc[:, :, i], i]
    mask = (T[:, :, 0] >= 0) * np.asarray(Gm)
    return B * mask[None] * np.exp(0.5j * t.sum())


def csqrt_mu(rule, D, p):
    return np.sqrt(Y.flat_mu(rule, D, p).astype(complex))


def first_c(rule, D, p, t, G1, f1, S):
    """exgc117.first at complex (p, t); returns the raw pieces (no adjoints taken)."""
    d0 = X.dmat(S, p); r = csqrt_mu(rule, D, p); ir = 1 / r
    pt = p + t; dt = X.dmat(S, pt); rt = csqrt_mu(rule, D, pt); irt = 1 / rt
    M1 = f1 * Bgen_c(rule, D, p, t, G1); Mb = f1 * Bgen_c(rule, D, pt, -t, G1)
    R1 = M1 / (rt[:, :, None] + r[:, None, :]); Rb = Mb / (r[:, :, None] + rt[:, None, :])
    Q1 = -R1 * irt[:, :, None] * ir[:, None, :]; Qb = -Rb * ir[:, :, None] * irt[:, None, :]
    S1 = R1 @ (d0 * ir[:, None, :]) + (rt[:, :, None] * dt) @ Q1; Sb = Rb @ (dt * irt[:, None, :]) + (r[:, :, None] * d0) @ Qb
    S0 = r[:, :, None] * d0 * ir[:, None, :]; S0t = rt[:, :, None] * dt * irt[:, None, :]
    return dict(S1=S1, Sb=Sb, pt=pt, rt=rt, dt=dt, irt=irt, R1=R1, Rb=Rb, Q1=Q1, d0=d0, r=r, ir=ir, S0=S0, S0t=S0t)


def cadj(Xc):
    """Analytic adjoint: Xc is the block evaluated at conjugated momenta."""
    return np.conj(np.swapaxes(Xc, -1, -2))


def respBc(m, L, q, es, a=A_MAP, spin=True, rule='W', pairs=None, shift=True):
    """Bilinear Pi_AB (per site) at complex external momentum q (4-vector, complex). Equals exgc117.respB for real q
    with shift=False (exactly) and to quadrature accuracy with shift=True."""
    D = 4; S = X.lat(D); q = np.asarray(q, complex); N = L ** D; I = np.eye(S['n']); n = len(es)
    assert np.any(q)
    G1 = [X.gf(D, e)[0] for e in es]; G2d = [X.gf(D, e)[1] for e in es]
    pairs = sorted({(min(A, B), max(A, B)) for A, B in pairs}) if pairs is not None else [(A, B) for A in range(n) for B in range(A, n)]
    G2 = {}
    for A, B in pairs:
        G2[(A, B)] = G2d[A] if A == B else 0.5 * (X.gf(D, np.asarray(es[A]) + np.asarray(es[B]))[1] - G2d[A] - G2d[B])
    f1 = 0.5; f2 = 0.5; Pm = np.zeros((n, n), complex)
    for lo in range(0, N, CH):
        p0, w = Z.mgrid(L, D, lo, min(N, lo + CH), a)
        # ---- zero-transfer seagull (q-independent, real grid) ----
        d0 = X.dmat(S, p0); r = np.sqrt(Y.flat_mu(rule, D, p0)); ir = 1 / r; S0 = r[:, :, None] * d0 * ir[:, None, :]
        Gp0 = w[:, None, None] * (m * I - (S0 - X.adj(S0))) / (Y.Ehat2(rule, p0) + m * m)[:, None, None]
        for A, B in pairs:
            M2 = f2 * Y.Bgen(rule, D, p0, np.zeros(4), G2[(A, B)]); R2 = M2 / (r[:, :, None] + r[:, None, :])
            Q2 = -R2 * ir[:, :, None] * ir[:, None, :]; Spp = 2 * (R2 @ (d0 * ir[:, None, :]) + (r[:, :, None] * d0) @ Q2)
            Pm[A, B] += -X.tr2(Gp0, Spp - X.adj(Spp))
        # ---- transfer pieces, each on its own (shifted) contour ----
        for t in (q, -q):
            p = p0 - t / 2 if shift else p0.astype(complex)
            pc, tc = np.conj(p), np.conj(t)
            F = [first_c(rule, D, p, t, G1[A], f1, S) for A in range(n)]
            Fc = [first_c(rule, D, pc, tc, G1[A], f1, S) for A in range(n)]
            f0, f0c = F[0], Fc[0]
            Gp = w[:, None, None] * (m * I - (f0['S0'] - cadj(f0c['S0']))) / (Y.Ehat2(rule, p) + m * m)[:, None, None]
            Gt = (m * I - (f0['S0t'] - cadj(f0c['S0t']))) / (Y.Ehat2(rule, f0['pt']) + m * m)[:, None, None]
            GX, GY = [], []
            for A in range(n):
                fa, fac = F[A], Fc[A]
                Yb = fa['S1'] - cadj(fac['Sb']); Xb = fa['Sb'] - cadj(fac['S1'])
                if spin: Yb = Yb + G.VR(p, t, es[A], f1); Xb = Xb + G.VR(fa['pt'], -t, es[A], f1)
                GX.append(Gp @ Xb); GY.append(np.ascontiguousarray(np.swapaxes(Gt @ Yb, -1, -2)))
            for A, B in pairs:
                pr = 0.5 * (np.dot(GX[A].reshape(-1), GY[B].reshape(-1)) + np.dot(GX[B].reshape(-1), GY[A].reshape(-1)))
                def spp_t(F_):
                    fa, fb = F_[A], F_[B]; r_, ir_, d0_ = fa['r'], fa['ir'], fa['d0']
                    RR = 0.5 * (fa['Rb'] @ fb['R1'] + fb['Rb'] @ fa['R1'])
                    QRQ = 0.5 * ((fa['Rb'] * fa['irt'][:, None, :]) @ fb['R1'] + (fb['Rb'] * fb['irt'][:, None, :]) @ fa['R1'])
                    RdQ = 0.5 * (fa['Rb'] @ fa['dt'] @ fb['Q1'] + fb['Rb'] @ fb['dt'] @ fa['Q1'])
                    R2 = -RR / (r_[:, :, None] + r_[:, None, :]); Q2 = (-R2 + QRQ) * ir_[:, :, None] * ir_[:, None, :]
                    return 2 * (R2 @ (d0_ * ir_[:, None, :]) + RdQ + (r_[:, :, None] * d0_) @ Q2)
                Spp = spp_t(F); Sppc = spp_t(Fc)
                Pm[A, B] += -X.tr2(Gp, Spp - cadj(Sppc)) + pr
    Pm = Pm / (N / 2); Pm = np.triu(Pm) + np.triu(Pm, 1).T
    return Pm


# ---------------- development checks ----------------
def dev():
    import exgc132 as K
    out = {}; L = 8; m = 0.3; es = K.ES; pr = K.PAIRS
    t0 = time.process_time(); qr = np.array([0, 0, 0, 0.07]); ref = H.respB(m, L, qr, es, pairs=pr); out['cpu_respB'] = time.process_time() - t0
    t0 = time.process_time(); a = respBc(m, L, qr, es, pairs=pr, shift=False); out['cpu_respBc'] = time.process_time() - t0
    b = respBc(m, L, qr, es, pairs=pr, shift=True)
    sc = np.abs(ref).max(); out['noshift_vs_respB'] = float(np.abs(a - ref).max() / sc); out['shift_vs_respB'] = float(np.abs(b - ref).max() / sc)
    # analyticity: Cauchy mean value on a circle in the complex q4 plane around a real point
    c0 = 0.07; rad = 0.03; th = 2 * np.pi * (np.arange(8) + 0.5) / 8
    vals = [respBc(m, L, [0.05, 0, 0, c0 + rad * np.exp(1j * x)], es, pairs=pr) for x in th]
    cen = respBc(m, L, [0.05, 0, 0, c0], es, pairs=pr)
    out['cauchy_mean_rel'] = float(np.abs(np.mean(vals, 0) - cen).max() / np.abs(cen).max())
    print(json.dumps(out, indent=1)); return out


if __name__ == '__main__' and sys.argv[1] == 'dev':
    dev()
