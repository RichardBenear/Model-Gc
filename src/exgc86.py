"""EX-GC86: local normal ordering (LNO) of the counted scalar vacuum, and the static firing-rate field around a source
(plan spec/EX-GC86_plan.md). E_ren[N] = E_vac[N] - sum_x eps(N_x), eps(N) = (1/V) 1/2 sum_p sqrt(N^4 lam_p + m^2 N^2).
Our construction; not LaViolette's Model G and not Chain Theory.

  python src/exgc86.py
"""
import json, platform, sys, time
from pathlib import Path
import numpy as np, scipy, scipy.sparse as sp, scipy.sparse.linalg as spl
sys.path.insert(0, str(Path(__file__).resolve().parent))
import exgc85 as P85
OUT = Path(__file__).resolve().parents[1] / 'results/EX-GC86'; OUT.mkdir(parents=True, exist_ok=True)
K0 = 0.028556                      # frozen in the plan (85, m = 0, L = 32)


def lam3(L):
    s = 4 * np.sin(np.pi * np.arange(L) / L) ** 2
    return s[:, None, None] + s[None, :, None] + s[None, None, :]


def eps_uniform(N, L, m):
    return 0.5 * np.sqrt(N ** 4 * lam3(L) + m ** 2 * N ** 2).sum() / L ** 3


def eps2(L, m):
    lam = lam3(L); w = np.sqrt(lam + m ** 2); good = w > 0
    return 0.5 * (3 * lam[good] / w[good] - lam[good] ** 2 / w[good] ** 3).sum() / L ** 3


# ---------------------------------------------------------------- T1 locality
def T1():
    out = {}
    for m in (0.0, 0.5):
        for L in (16, 24, 32):
            e2 = eps2(L, m); rows = [P85.second(L, j, m) for j in (1, 2, 3, 4)]
            kh = np.array([r['khat2'] for r in rows]); Pr = np.array([r['Pi'] for r in rows]) - e2
            c = np.polyfit(kh[:3], Pr[:3], 2)
            out[f'm{m:g}_L{L}'] = dict(eps2=e2, khat2=kh.tolist(), Pi_ren=Pr.tolist(), a=c[2], K=c[1], c4=c[0],
                                       a_rel=c[2] / e2, Pi_ren_over_khat2=(Pr / kh).tolist())
    return out


# ---------------------------------------------------------------- T2 positivity (full 3D, L = 8)
def Kmat3(L):
    I = sp.identity(L, format='csr'); K1 = sp.csr_matrix(P85.lap1(L))
    return (sp.kron(sp.kron(K1, I), I) + sp.kron(sp.kron(I, K1), I) + sp.kron(sp.kron(I, I), K1)).toarray()


def Evac3(N, K, m):
    D = (N ** 2).ravel(); w = np.linalg.eigvalsh(D[:, None] * K * D[None, :] + np.diag(m ** 2 * D))
    return 0.5 * np.sqrt(np.clip(w, 0, None)).sum()


def T2(L=8, n=20):
    rng = np.random.default_rng(20261203); K = Kmat3(L); x = np.arange(L); res = {}
    for m in (0.0, 0.5):
        vals = []
        for i in range(n):
            d = np.zeros((L, L, L))
            for _ in range(6):
                kv = rng.integers(-2, 3, 3); ph = rng.uniform(0, 2 * np.pi)
                d += np.cos(2 * np.pi * (kv[0] * x[:, None, None] + kv[1] * x[None, :, None] + kv[2] * x[None, None, :]) / L + ph)
            if np.allclose(d, d.mean()): continue
            rms = rng.uniform(0.02, 0.2); d *= rms / np.sqrt((d ** 2).mean()); N = 1 + d
            sub = sum(eps_uniform(v, L, m) for v in N.ravel())
            vals.append(dict(rms=rms, E_ren=Evac3(N, K, m) - sub))
        res[f'm{m:g}'] = dict(min=min(v['E_ren'] for v in vals), max=max(v['E_ren'] for v in vals), rows=vals)
    return res


# ---------------------------------------------------------------- T3 excitations source N
def T3(L=8, eta=1e-4):
    K = Kmat3(L); res = {}
    for m in (0.0, 0.5):
        def om(N):
            D = np.full(L ** 3, N ** 2); return np.sqrt(np.clip(np.linalg.eigvalsh(D[:, None] * K * D[None, :] + np.diag(m ** 2 * D)), 0, None))
        w = om(1.0); q = (om(1 + eta) - om(1 - eta)) / (2 * eta); g = w > 1e-6
        pred = (2 - m ** 2 / w[g] ** 2) * w[g]
        res[f'm{m:g}'] = dict(max_rel=float(np.abs(q[g] - pred).max() / np.abs(pred).max()), qE_range=[float((q[g] / w[g]).min()), float((q[g] / w[g]).max())])
    return res


# ---------------------------------------------------------------- T4/T5 field around a source
def kernel_sum(L):
    s = 4 * np.sin(np.pi * np.arange(L) / L) ** 2; w = np.sqrt(s[:, None, None] + s[None, :, None] + s[None, None, :])
    Pi = np.zeros((L, L, L)); cache = {}
    for a in range(L):
        for b in range(L):
            for c in range(L):
                key = tuple(sorted((min(a, L - a), min(b, L - b), min(c, L - c))))
                if key not in cache:
                    if key == (0, 0, 0): cache[key] = 0.0; continue
                    ws = np.roll(w, shift=(-key[0], -key[1], -key[2]), axis=(0, 1, 2)); den = ws + w
                    cache[key] = float(np.where(den > 0, (ws - w) ** 2 / np.where(den > 0, den, 1), 0).sum() / L ** 3)
                Pi[a, b, c] = cache[key]
    return Pi


def T4(L=32, sigma=1.5):
    Pr = kernel_sum(L); x = np.arange(L); dx = np.minimum(x, L - x)
    r2 = dx[:, None, None] ** 2 + dx[None, :, None] ** 2 + dx[None, None, :] ** 2
    q = np.exp(-r2 / (2 * sigma ** 2)); q /= q.sum(); qk = np.fft.fftn(q)
    kh = lam3(L); e = eps_uniform(1.0, L, 0.0)
    with np.errstate(divide='ignore', invalid='ignore'):
        dsub = np.where(kh > 0, -qk / Pr, 0); dref = np.where(kh > 0, -qk / (K0 * kh), 0); duns = np.where(kh > 0, -qk / (Pr + 2 * e), 0)
    dsub, dref, duns = (np.real(np.fft.ifftn(z)) for z in (dsub, dref, duns))
    C3 = float(np.abs(np.real(np.fft.ifftn(Pr * np.fft.fftn(dsub))) + (q - q.mean())).max())
    # C4: real-space conjugate gradients for K0 Lap dref = q - mean
    I = sp.identity(L, format='csr'); K1 = sp.csr_matrix(P85.lap1(L))
    A = K0 * (sp.kron(sp.kron(K1, I), I) + sp.kron(sp.kron(I, K1), I) + sp.kron(sp.kron(I, I), K1)).tocsr()
    sol, info = spl.cg(A, -(q - q.mean()).ravel(), rtol=1e-14, maxiter=20000); sol = sol.reshape(L, L, L); sol -= sol.mean()
    C4 = float(np.abs(sol - dref).max() / np.abs(dref).max())
    axis = [dict(r=float(n), sub=dsub[n, 0, 0], ref=dref[n, 0, 0], uns=duns[n, 0, 0]) for n in range(1, 13)]
    diag = [dict(r=float(n * np.sqrt(2)), sub=dsub[n, n, 0], ref=dref[n, n, 0], uns=duns[n, n, 0]) for n in range(1, 9)]
    for row in axis + diag:
        row['ratio'] = row['sub'] / row['ref']; row['uns_over_sub'] = row['uns'] / row['sub']
    sel = [r for r in axis + diag if 6 - 1e-9 <= r['r'] <= 10 + 1e-9]
    r8 = [r for r in axis if r['r'] == 8][0]
    return dict(Pi_axis=[float(Pr[j, 0, 0]) for j in range(1, 5)], Pi_110_L=float(Pr[1, 1, 0]), axis=axis, diag=diag,
                P5_ratio_range=[min(r['ratio'] for r in sel), max(r['ratio'] for r in sel)], P6=abs(r8['uns_over_sub']), C3=C3, C4=C4, cg_info=info,
                Pi_ren_small=dict(j1=float(Pr[1, 0, 0]), j110=float(Pr[1, 1, 0])))


def C2(L=8):
    """Kernel sum vs full 3D diagonalisation, k = (1, 1, 0)."""
    K = Kmat3(L); x = np.arange(L); cs = np.cos(2 * np.pi * (x[:, None, None] + x[None, :, None]) / L) * np.ones((1, 1, L))
    E0 = Evac3(np.ones((L, L, L)), K, 0.0); c = []
    for ep in (0.01, 0.02):
        c.append((Evac3(1 + ep * cs, K, 0.0) + Evac3(1 - ep * cs, K, 0.0) - 2 * E0) / ep ** 2 / (cs ** 2).sum())
    Pi_diag = (4 * c[0] - c[1]) / 3 - 2 * eps_uniform(1.0, L, 0.0)
    Pi_sum = kernel_sum(L)[1, 1, 0]; return dict(diag=Pi_diag, sum=Pi_sum, rel=abs(Pi_diag - Pi_sum) / abs(Pi_sum))


def main():
    t0 = time.process_time(); res = dict(meta=dict(platform=platform.platform(), python=sys.version.split()[0], numpy=np.__version__, scipy=scipy.__version__), K0=K0)
    res['T1'] = T1(); print('T1', {k: (v['a_rel'], v['K']) for k, v in res['T1'].items()}, flush=True)
    res['T3'] = T3(); print('T3', res['T3'], flush=True)
    res['T2'] = T2(); print('T2', {k: (v['min'], v['max']) for k, v in res['T2'].items()}, flush=True)
    res['C2'] = C2(); print('C2', res['C2'], flush=True)
    res['T4'] = T4(); t = res['T4']
    s1 = res['T1']['m0_L32']; e2 = s1['eps2']
    res['C1'] = dict(sum=t['Pi_axis'], diag=s1['Pi_ren'], rel=max(abs(a - b) / abs(b) for a, b in zip(t['Pi_axis'], s1['Pi_ren'])))
    print('T4 P5', t['P5_ratio_range'], 'P6', t['P6'], 'C1', res['C1']['rel'], 'C3', t['C3'], 'C4', t['C4'], flush=True)
    for r in t['axis'] + t['diag']: print(f"  r {r['r']:.2f} sub {r['sub']:.4e} ref {r['ref']:.4e} ratio {r['ratio']:.4f} uns/sub {r['uns_over_sub']:.2e}")
    res['cpu_s'] = time.process_time() - t0
    (OUT / 'EX-GC86_results.json').write_text(json.dumps(res, indent=1, default=float) + '\n'); print('cpu', res['cpu_s'])


if __name__ == '__main__':
    main()
