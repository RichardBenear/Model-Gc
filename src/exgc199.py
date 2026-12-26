"""EX-GC199 (exploratory): the smallest real-time 1+1 rule that adds cells.  CVM, our construction.  Forecasts: explore/LOG.md row.
Ring of n cells, two sites each (positions j - 1/4, j + 1/4), free fermion, on-site +-m, hop -1 inside a cell and +1 between cells: E^2 = m^2 + 4 sin^2(P/2),
half filled, light speed 1 cell per unit time.  Adding a cell: single-particle isometry V (stretch by one cell spread over width w), plus one new filled orbital.
python src/exgc199.py            -> amplitudes, L1 L2 L3 L5      python src/exgc199.py sim [runs]   -> L4"""
import os
for k in ('OMP_NUM_THREADS', 'OPENBLAS_NUM_THREADS', 'MKL_NUM_THREADS'): os.environ[k] = '1'
import json, sys, time
from functools import lru_cache
from multiprocessing import Pool
from pathlib import Path
import numpy as np
OUT = Path('results/EX-GC199'); CSTAR = 1 / (24 * np.pi)
def ham(n, m):
    H = np.zeros((2 * n, 2 * n)); a = np.arange(n); H[2 * a, 2 * a], H[2 * a + 1, 2 * a + 1] = m, -m; b = 2 * ((a + 1) % n); H[2 * a, 2 * a + 1] = H[2 * a + 1, 2 * a] = -1; H[2 * a + 1, b] = H[b, 2 * a + 1] = 1; return H
def isometry(n, w, J):
    """columns: old sites (n cells); rows: new sites (n + 1 cells); the new cell is number J (centre of the stretch)"""
    N = n + 1; V = np.zeros((2 * N, 2 * n))
    if w == 0:
        old = 0
        for j in range(N):
            if j != J: V[2 * j, 2 * old] = V[2 * j + 1, 2 * old + 1] = 1; old += 1
        return V
    r = (np.arange(2 * N) - (2 * J + .5)) / 2; r = (r + N / 2) % N - N / 2                                         # distance of each new site from the centre, in cells
    S = np.where(np.abs(r) < w, .5 * (1 + r / w + np.sin(np.pi * r / w) / np.pi), (r > 0) * 1.); dS = np.where(np.abs(r) < w, (1 + np.cos(np.pi * r / w)) / (2 * w), 0)
    y = r - (S - .5)                                                                                               # old distance from the centre; the centre sits at old position J - 1/2
    xold = (J - .5) + y; q = np.arange(n) - (n - 1) / 2 if n % 2 else np.arange(n) - n // 2
    for s in (0, 1):
        rows = np.arange(s, 2 * N, 2); d = xold[rows][:, None] - (np.arange(n) + (s - .5) / 2)[None]; ker = np.cos(2 * np.pi * d[..., None] * q / n).mean(-1); V[rows, s::2] = ker * np.sqrt(np.clip(1 - dS[rows], 0, None))[:, None]
    u, _, vt = np.linalg.svd(V, full_matrices=False); return u @ vt
def filled(V, H):
    u = np.linalg.svd(V)[0][:, V.shape[1]:]; e, c = np.linalg.eigh(u.T @ H @ u); return u @ c[:, 0]
def bands(n, m):
    """momentum eigenvectors in the site-position gauge: occ[P], emp[P], energies"""
    P = 2 * np.pi * (np.arange(n) - n // 2) / n; f = -np.exp(.5j * P) + np.exp(-.5j * P); E = np.sqrt(m * m + np.abs(f) ** 2)      # f = <A|H|B> with sites half a cell apart
    e = np.array([E + m, f.conj()]); o = np.array([-f, E + m + 0j]); e = e / np.linalg.norm(e, axis=0); o = o / np.linalg.norm(o, axis=0); x = (np.arange(2 * n) - .5) / 2
    wave = lambda u: np.exp(1j * np.outer(x, P)) * np.where((np.arange(2 * n) % 2 == 0)[:, None], u[0], u[1]) / np.sqrt(n); return P, E, wave(o), wave(e), o, e
def amplitudes(n, m, w):
    """X[emp P', occ P] for one added cell at the origin of the new ring's momentum phases, times the number of cells"""
    N = n + 1; H = ham(N, m); J = N // 2; V = isometry(n, w, J); occ = np.linalg.eigh(ham(n, m))[1][:, :n]; O = np.c_[V @ occ, filled(V, H)]
    P, E, wo, we, o, e = bands(N, m); M = wo.conj().T @ O; X = (we.conj().T @ O) @ np.linalg.inv(M); ph = np.exp(1j * P * J); X = ph[:, None] * X * ph.conj()[None]
    # reverse: remove the cell from the new ring's vacuum
    U = np.linalg.eigh(H)[1][:, :N]; g = filled(V, H); null = np.linalg.svd((g @ U)[None])[2][1:].T; R = V.T @ (U @ null); Pn, En, won, wen, _, _ = bands(n, m); Y = (wen.conj().T @ R) @ np.linalg.inv(won.conj().T @ R); phn = np.exp(1j * Pn * (J - .5)); Y = phn[:, None] * Y * phn.conj()[None]
    return dict(P=P, E=E, A=N * X, o=o, e=e, norm=abs(np.linalg.det(M)) ** 2, P_rem=Pn, A_rem=n * Y)
def tick(P, o, e, m, q):
    """B_k[P] = <P + k| sum_x e^{ikx} h_x |P>, k = q steps: on-site terms at the sites, hops at the bond centres"""
    N = len(P); k = 2 * np.pi * q / N; i = (np.arange(N) + q) % N; Q = P + k; wrap = np.where(Q > P.max() + 1e-9, -1., 1.); oP, eQ = o, e[:, i]     # wrap: unused for the small momenta scored
    a, b = eQ.conj(), oP; hop = lambda s: s * (a[0] * b[1] * np.exp(1j * (P + Q) / 4 * np.sign(-s)) + a[1] * b[0] * np.exp(-1j * (P + Q) / 4 * np.sign(-s)))
    return m * (a[0] * b[0] - a[1] * b[1]) + hop(-1.) + hop(1.), i, k
def main():
    V = {}; WS, MS, n = (0, 2, 4, 8, 16), (.05, .1, .2), 399; L1, L2, rem, C, Ck, tau = {}, {}, {}, {}, {}, {}
    for w in WS:
        for m in MS:
            r = amplitudes(n, m, w); P, E, A = r['P'], r['E'], r['A']; N = n + 1; a = np.diag(A); c = P * m / (2 * (P ** 2 + m ** 2)); tag = f'w{w}_m{m}'
            s = (P > 0) & (P <= .3); L1[tag] = float((np.abs(np.abs(a[s]) / c[s] - 1)).max()); worst = 0
            for q in range(1, int(.2 * N / 2 / np.pi) + 1):
                B, i, k = tick(P, r['o'], r['e'], m, q); Ak = A[i, np.arange(N)]; Ep = E + E[i]; t = (np.abs(P) <= .3) & (np.abs(P + k) <= .3); lhs, rhs = k * k * Ak[t], Ep[t] * B[t]; worst = max(worst, np.linalg.norm(lhs - rhs) / np.linalg.norm(rhs))
                if q in (1, 3, 6, 12): Ck[f'{tag}_k{k:.4f}'] = float((np.abs(Ak) ** 2 / Ep).sum() / N / CSTAR)
            L2[tag] = float(worst); Ep = 2 * E; C[tag] = float((np.abs(a) ** 2 / Ep).sum() / N / CSTAR); low = np.abs(P) < 1
            rem[tag] = float(np.abs(np.diag(r['A_rem'])[np.abs(r['P_rem']) <= .3] + np.interp(r['P_rem'][np.abs(r['P_rem']) <= .3], P, np.diag(A).real) + 1j * np.interp(r['P_rem'][np.abs(r['P_rem']) <= .3], P, np.diag(A).imag)).max() / np.abs(c).max())
            g = lambda t: float((np.abs(a) ** 2 * t / 2 / np.tan(Ep * t / 2)).sum() / N / CSTAR); ts = np.arange(.5, 2 * np.pi / Ep.max(), .002); gv = np.array([g(t) for t in ts]); z = np.where(gv < 0)[0]
            # smooth reading near the pole: first sign change past pi/E_max; also where the high-energy part alone would supply -1 (total 0 for a gapped field is the same condition at k = 0)
            tau[tag] = dict(pi_over_Emax=float(np.pi / Ep.max()), tau_star=float(ts[z[0]]) if len(z) else None, share_above_P1=float((np.abs(a[~low]) ** 2 / Ep[~low]).sum() / (np.abs(a) ** 2 / Ep).sum()), norm=float(r['norm']))
    f = lambda w: [C[f'w{w}_m{m}'] for m in MS]
    V['L1'] = dict(worst=L1, ok=bool(max(v for t, v in L1.items() if t.split('_')[0] in ('w0', 'w4', 'w16') and not t.endswith('0.05')) < .05)); V['L2'] = dict(worst=L2, removal_vs_minus_adding=rem, ok=bool(max(L2.values()) < .1))
    V['L3'] = dict(C_over_target=C, C_at_k=Ck, ok_positive=bool(min(C.values()) > 0 and min(Ck.values()) > 0), ok_mass=bool(all(max(f(w)) / min(f(w)) < 1.1 for w in WS)), ok_w16=bool(max(abs(x - 1) for x in f(16)) < .1), ok_w0=bool(min(f(0)) > 2)); V['L3']['ok'] = all(V['L3'][x] for x in ('ok_positive', 'ok_mass', 'ok_w16', 'ok_w0'))
    t0, t4 = [tau[f'w{w}_m0.1']['tau_star'] for w in (0, 4)]; V['L5'] = dict(tau=tau, ok=bool(t0 is not None and (t4 is None or abs(t4 / t0 - 1) > .1)))
    OUT.mkdir(exist_ok=True, parents=True); (OUT / 'EX-GC199_score.json').write_text(json.dumps(V, indent=1)); print(json.dumps(V, indent=0))
def held():
    """Amendment 1: row 1 with the corrected sign, k^2 A = - E B, on new widths, masses and ring"""
    n, out = 299, {}
    for w in (0, 3, 6):
        for m in (.15, .25):
            r = amplitudes(n, m, w); P, E, A = r['P'], r['E'], r['A']; N = n + 1; res = []
            for q in range(1, int(min(.2, .8 / max(w, 1)) * N / 2 / np.pi) + 1): B, i, k = tick(P, r['o'], r['e'], m, q); t = (np.abs(P) <= .2) & (np.abs(P + k) <= .2); rhs = (E + E[i])[t] * B[t]; res.append(float(np.linalg.norm(k * k * A[i, np.arange(N)][t] + rhs) / np.linalg.norm(rhs)))
            out[f'w{w}_m{m}'] = res
    out['ok'] = bool(max(out['w3_m0.15'] + out['w3_m0.25']) < .15 and max(out['w6_m0.15'] + out['w6_m0.25']) < .1 and min(out['w0_m0.15'] + out['w0_m0.25']) > 1); (OUT / 'EX-GC199_held.json').write_text(json.dumps(out, indent=1)); print(json.dumps(out))
def scan():
    """post hoc: which widths satisfy row 1, and the add-add coefficient for each (units of 1/24 pi)"""
    out = {}
    for w in (0, .3, 1, 1.25, 1.5, 2, 3, 4, 8, 16):
        for m in (.1, .2):
            n = 199; r = amplitudes(n, m, w); P, E, A = r['P'], r['E'], r['A']; N = n + 1; a = np.diag(A); b = np.diag(r['A_rem']); at = lambda x: np.interp(P, r['P_rem'], x, period=2 * np.pi); b = at(b.real) + 1j * at(b.imag); B, i, k = tick(P, r['o'], r['e'], m, 1); t = (np.abs(P) <= .2) & (np.abs(P + k) <= .2); rhs = (E + E[i])[t] * B[t]
            out[f'w{w}_m{m}'] = dict(row1_residual=float(np.linalg.norm(k * k * A[i, np.arange(N)][t] + rhs) / np.linalg.norm(rhs)), add_add=float((-(b.conj() * a).real / (2 * E)).sum() / N / CSTAR), add_remove=float((np.abs(a) ** 2 / (2 * E)).sum() / N / CSTAR))
    (OUT / 'EX-GC199_scan.json').write_text(json.dumps(out, indent=1)); [print(k, v) for k, v in out.items()]
def sim2(R):
    """Amendment 2: width 2, new seeds"""
    global W4; W4 = 2
    with Pool(4) as p: r = np.array(p.map(one, range(500000, 500000 + R), chunksize=8))
    x = r[:, 0] / r[:, 2] / CSTAR * ADD / (ADD - 1); c, se = x.mean(), x.std(ddof=1) / R ** .5; out = dict(runs=R, C_sim=c, se=se, add_add=.865, add_remove=1.18, ok=bool(abs(c - .865) < .05 and 1.18 - c > 5 * se)); (OUT / 'EX-GC199_sim2.json').write_text(json.dumps(out, indent=1)); np.savez_compressed(OUT / 'sim2.npz', r=r); print(out)
def absorb():
    """post hoc: the second added cell absorbs the pair with the REMOVAL amplitude, so the exact pair coefficient is -sum A A_rem / E, not sum A^2 / E"""
    out = {}
    for w in (0, 2, 4, 16):
        for m in (.1, .2, .4):
            r = amplitudes(199, m, w); a, P = np.diag(r['A']), r['P']; b = np.diag(r['A_rem']); at = lambda x: np.interp(P, r['P_rem'], x, period=2 * np.pi); b = at(b.real) + 1j * at(b.imag); E = 2 * r['E']; out[f'w{w}_m{m}'] = dict(A2=float((np.abs(a) ** 2 / E).sum() / len(P) / CSTAR), A_Arem=float((-(b.conj() * a).real / E).sum() / len(P) / CSTAR))
    (OUT / 'EX-GC199_absorb.json').write_text(json.dumps(out, indent=1)); print(json.dumps(out, indent=0))
M4, W4, N0, ADD, T = .4, 4, 48, 24, 24.
@lru_cache(None)
def eig(n): return np.linalg.eigh(ham(n, M4))
@lru_cache(None)
def iso(n): V = isometry(n, W4, 0); return V, filled(V, ham(n + 1, M4))
def one(s):
    """exact state, cells added at random times and places; returns log of the vacuum amplitude after removing the ground-state energy phase"""
    rng = np.random.default_rng([199, 4, s]); t = np.sort(rng.random(ADD)) * T; n = N0; e, U = eig(n); Psi = U[:, :n].astype(complex); last = 0.; lg = 0j; sg = 1.; K2nT = 0.
    for ti in list(t) + [T]:
        e, U = eig(n); c = U.T @ Psi; Psi = U @ (np.exp(-1j * e * (ti - last))[:, None] * c); lg += 1j * e[:n].sum() * (ti - last); K2nT += (ti - last) / n * (ADD / T) ** 2; last = ti
        if ti == T and n == N0 + ADD: break
        V, g = iso(n); r = 2 * rng.integers(n + 1); q = 2 * rng.integers(n); vac = np.c_[V @ np.roll(U[:, :n], q, 0), g]; Psi = np.c_[V @ np.roll(Psi, q, 0), g]; Un = eig(n + 1)[1][:, :n + 1]; d = np.linalg.slogdet(Un.T @ vac)[0]
        rot = np.linalg.slogdet(eig(n)[1][:, :n].T @ np.roll(U[:, :n], q, 0))[0]; sg *= d * rot; Psi = np.roll(Psi, r, 0); sg *= np.linalg.slogdet(Un.T @ np.roll(Un, r, 0))[0]; n += 1
        sg *= rot                                                                                                  # vac already carries the rolled frame: keep only d and the final roll
    U = eig(n)[1][:, :n]; sn, la = np.linalg.slogdet(U.T.conj() @ Psi); z = np.log(sn * sg + 0j) + la + lg; return [float((z.imag + np.pi) % (2 * np.pi) - np.pi), float(z.real), K2nT]
def sim(R):
    t = time.time()
    with Pool(4) as p: r = np.array(p.map(one, range(R), chunksize=8))
    n = N0 + ADD // 2; a = amplitudes(n - 1, M4, W4); Ck = float((np.abs(np.diag(a['A'])) ** 2 / (2 * a['E'])).sum() / n); E2, w2 = 2 * a['E'], np.abs(np.diag(a['A'])) ** 2 / n; fin = float((w2 * (1 / E2 - np.sin(E2 * T) / E2 ** 2 / T)).sum())
    x = r[:, 0] / r[:, 2]; out = dict(runs=R, C_sim=x.mean() / CSTAR, se=x.std(ddof=1) / R ** .5 / CSTAR, C_pred=Ck / CSTAR, C_pred_finite_T=fin / CSTAR, mean_log_norm=r[:, 1].mean(), phase_mean=r[:, 0].mean(), phase_sd=r[:, 0].std(), core_h=4 * (time.time() - t) / 3600); out['ok'] = bool(abs(out['C_sim'] / out['C_pred'] - 1) < .2)
    (OUT / 'EX-GC199_sim.json').write_text(json.dumps(out, indent=1)); np.savez_compressed(OUT / 'sim.npz', r=r); print(json.dumps(out, indent=0))
if __name__ == '__main__': sim(int(sys.argv[2])) if sys.argv[1:2] == ['sim'] else held() if sys.argv[1:2] == ['held'] else sim2(int(sys.argv[2])) if sys.argv[1:2] == ['sim2'] else scan() if sys.argv[1:2] == ['scan'] else absorb() if sys.argv[1:2] == ['absorb'] else main()
