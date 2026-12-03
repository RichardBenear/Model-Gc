"""EX-GC85: induced stiffness of the firing-rate field N from the zero-point energy of a counted lattice scalar
(plan spec/EX-GC85_plan.md). Counting weights (37B + equivalence principle): kinetic N^-4, gradient 1, mass N^-2.
Static N_x = 1 + eps cos(k x); modes: omega^2 N^-4 u = (-Lap + m^2 N^-2) u; E_vac = 1/2 sum omega.
Our construction; not LaViolette's Model G and not Chain Theory.

  python src/exgc85.py
"""
import json, platform, sys, time
from pathlib import Path
import numpy as np, scipy
OUT = Path(__file__).resolve().parents[1] / 'results/EX-GC85'; OUT.mkdir(parents=True, exist_ok=True)
EPS = (0.01, 0.02)


def lap1(L):
    K = 2 * np.eye(L) - np.eye(L, k=1) - np.eye(L, k=-1); K[0, -1] = K[-1, 0] = -1; return K


def mu_perp(L):
    s = 4 * np.sin(np.pi * np.arange(L) / L) ** 2; m = (s[:, None] + s[None, :]).ravel()
    u, c = np.unique(np.round(m, 13), return_counts=True); return u, c


def E_block(L, N, m):
    """Exact E_vac for N depending on x only: L^2 transverse blocks of L x L symmetric problems D (K + mu + m^2 D^-1) D."""
    D = N ** 2; K = lap1(L); mus, cnt = mu_perp(L)
    A = D[:, None] * K * D[None, :] + np.diag(m ** 2 * D)
    tot = 0.0
    for mu, c in zip(mus, cnt):
        w = np.linalg.eigvalsh(A + np.diag(mu * D * D)); tot += c * 0.5 * np.sqrt(np.clip(w, 0, None)).sum()
    return tot


def E_full(L, N, m):
    """Separate path (C2): full 3D generalised problem, no transverse separation."""
    I = np.eye(L); K1 = lap1(L)
    K = np.kron(np.kron(K1, I), I) + np.kron(np.kron(I, K1), I) + np.kron(np.kron(I, I), K1)
    D = np.repeat(N ** 2, L * L)                       # x is the slowest index
    w = np.linalg.eigvalsh(D[:, None] * K * D[None, :] + np.diag(m ** 2 * D))
    return 0.5 * np.sqrt(np.clip(w, 0, None)).sum()


def second(L, j, m, Efun=E_block):
    x = np.arange(L); shape = np.ones(L) if j == 0 else np.cos(2 * np.pi * j * x / L)
    E0 = Efun(L, np.ones(L), m); c = {}; lin = {}
    for e in EPS:
        Ep, Em = Efun(L, 1 + e * shape, m), Efun(L, 1 - e * shape, m)
        sd2 = (shape ** 2).sum() * L * L                # sum_x delta^2 / eps^2 over the 3D lattice
        c[e] = (Ep + Em - 2 * E0) / e ** 2 / sd2          # Ep + Em - 2E0 = 2 x (1/2 Pi sum delta^2)
        lin[e] = (Ep - Em) / (2 * e) / L ** 3
    Pi = (4 * c[EPS[0]] - c[EPS[1]]) / 3; A = (4 * lin[EPS[0]] - lin[EPS[1]]) / 3
    return dict(j=j, khat2=4 * np.sin(np.pi * j / L) ** 2, Pi=Pi, Pi_eps=[c[e] for e in EPS], A=A, e=E0 / L ** 3,
                C3=abs(c[EPS[0]] - c[EPS[1]]) / abs(c[EPS[0]]))


def pert(L, j, m):
    """C4: Daleckii-Krein second derivative of Tr sqrt(A(eps)) in the flat plane-wave basis (massive only)."""
    x = np.arange(L); cs = np.cos(2 * np.pi * j * x / L); K1 = lap1(L); mus, cnt = mu_perp(L)
    F = np.exp(2j * np.pi * np.outer(x, x) / L) / np.sqrt(L)   # columns: plane waves
    tot = 0.0
    for mu, cc in zip(mus, cnt):
        K = K1 + mu * np.eye(L); C = np.diag(cs)
        A1 = 2 * (C @ K + K @ C) + 2 * m ** 2 * C; A2 = 2 * (C @ C @ K + K @ C @ C + 4 * C @ K @ C) + 2 * m ** 2 * C @ C
        lam = (4 * np.sin(np.pi * x / L) ** 2 + mu + m ** 2)
        a1 = F.conj().T @ A1 @ F; a2 = np.real(np.diag(F.conj().T @ A2 @ F))
        sq = np.sqrt(lam)
        d2 = (a2 / (2 * sq)).sum() + (np.abs(a1) ** 2 * dd2(sq)).sum()
        tot += cc * 0.5 * d2
    sd2 = (cs ** 2).sum() * L * L
    return tot / sd2                # E = E0 + 1/2 eps^2 d2E/deps^2 = E0 + 1/2 Pi sum delta^2 => Pi = d2E/deps^2 / sum(delta^2/eps^2)


def dd2(sq):
    """Second divided difference f[l_i, l_i, l_j] summed form: d2/de2 sum f(lam) has term sum_ij |A1_ij|^2 f[l_i,l_j,l_i]...
    For f = sqrt: sum_i f'(l_i)A2_ii + sum_{i,j} |A1_ij|^2 * f^[2](l_i, l_j, l_i) where
    f^[2](a,b,a) = (f'(a) - f[a,b]) / (a - b), and f^[2](a,a,a) = f''(a)/2. Returned with the factor 1 (the sum over
    ordered pairs counts both orders, matching d2/de2 = sum f' A2_ii + 2 sum_{i<j}... handled by symmetry)."""
    a = sq[:, None]; b = sq[None, :]
    fp = 1 / (2 * a); fab = 1 / (a + b); la, lb = a ** 2, b ** 2
    with np.errstate(divide='ignore', invalid='ignore'):
        g = (fp - fab) / (la - lb)
    same = np.isclose(la, lb, rtol=0, atol=1e-13)
    g = np.where(same, -1 / (8 * a ** 3), g)          # f''(a)/2 = -1/(8 a^{3/2}) with a = lam: here a = sqrt(lam)
    return 2 * g


def main():
    t0 = time.process_time(); res = dict(meta=dict(platform=platform.platform(), python=sys.version.split()[0], numpy=np.__version__, scipy=scipy.__version__))
    for m in (0.0, 0.5):
        for L in (16, 24, 32):
            rows = [second(L, j, m) for j in (0, 1, 2, 3, 4)]
            kh = np.array([r['khat2'] for r in rows[1:4]]); P = np.array([r['Pi'] for r in rows[1:4]])
            c = np.polyfit(kh, P, 2); K = c[1]; P0fit = c[2]
            res[f'm{m:g}_L{L}'] = dict(rows=rows, K=K, Pi0_fit=P0fit, Pi0_uniform=rows[0]['Pi'], A=rows[0]['A'], e=rows[0]['e'],
                                       ell=float(np.sqrt(K / rows[0]['Pi'])) if K > 0 and rows[0]['Pi'] > 0 else None,
                                       G_ind=1 / (4 * np.pi * K) if K > 0 else None, Pi0_over_2e=rows[0]['Pi'] / (2 * rows[0]['e']), A_over_2e=rows[0]['A'] / (2 * rows[0]['e']),
                                       resid_fit=float(np.abs(np.polyval(c, kh) - P).max()), Pi_j4_pred=float(np.polyval(c, rows[4]['khat2'])), Pi_j4=rows[4]['Pi'])
            print(m, L, 'e', rows[0]['e'], 'A', rows[0]['A'], 'Pi0', rows[0]['Pi'], 'Pi(k)', [round(r['Pi'], 8) for r in rows[1:]], 'K', K, flush=True)
    res['C2'] = {}
    for L in (8, 12):
        for m in (0.0, 0.5):
            a = second(L, 1, m)['Pi']; b = second(L, 1, m, E_full)['Pi']; res['C2'][f'm{m:g}_L{L}'] = dict(block=a, full=b, rel=abs(a - b) / abs(b))
    a = second(16, 1, 0.5)['Pi']; b = pert(16, 1, 0.5); res['C4'] = dict(diag=a, pert=b, rel=abs(a - b) / abs(a))
    res['C1'] = float(np.abs(np.sort(np.linalg.eigvalsh(lap1(16))) - np.sort(4 * np.sin(np.pi * np.arange(16) / 16) ** 2)).max())
    res['cpu_s'] = time.process_time() - t0
    (OUT / 'EX-GC85_results.json').write_text(json.dumps(res, indent=1, default=float) + '\n')
    print('C1', res['C1'], 'C2', res['C2'], 'C4', res['C4'], 'cpu', res['cpu_s'])


if __name__ == '__main__':
    main()
