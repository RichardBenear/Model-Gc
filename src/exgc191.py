"""EX-GC191 (exploratory): does the scale kinetic term from counting gluings have Friedmann's sign relative to conserved
matter, and which signed or complex weights would?  Plan spec/EX-GC191_plan.md with Amendment 1.  CVM, our construction.
Layer T0(l1,l2) = C(l1+l2,l1) 2^-(l1+l2+1) exp(-lam (l1+l2)/2).  Summing over the number of layers gives
(1 - e^-M T)^-1; away from the source each column obeys e^-M T psi = psi (the lattice constraint).
kappa = -d ln psi/dl, R = l d(kappa^2)/dM.  General relativity: R < 0.
python src/exgc191.py -> results/EX-GC191/EX-GC191_results.json"""
import os
for k in ('OMP_NUM_THREADS', 'OPENBLAS_NUM_THREADS', 'MKL_NUM_THREADS'): os.environ[k] = '1'
import json, time, platform, itertools
from pathlib import Path
import numpy as np
from scipy.special import gammaln

LAMS, M0, DM, SRC = (0.01, 0.02), 0.1, 0.05, 20
READ = np.arange(50, 201, 10)

def lnbin(n, k): return gammaln(n + 1) - gammaln(k + 1) - gammaln(n - k + 1)

def layer(L, lam):
    l = np.arange(1, L + 1.0); a, b = np.meshgrid(l, l, indexing='ij'); n = a + b
    return np.exp(lnbin(n, a) - (n + 1) * np.log(2) - lam * n / 2), a, b

def column(T, z):
    """column of (1 - z T)^-1 at the source"""
    e = np.zeros(len(T), complex if np.iscomplexobj(T) or np.iscomplex(z) else float); e[SRC - 1] = 1
    return np.linalg.solve(np.eye(len(T)) - z * T, e)

def kappa2(psi, step=1):
    i = READ - 1; r = psi[i + step] / psi[i - step]
    return (-np.log(r) / (2 * step)) ** 2

def response(psi_of_M, step=1):
    return READ * (kappa2(psi_of_M(M0 + DM), step) - kappa2(psi_of_M(M0 - DM), step)) / (2 * DM)

def summary(R):
    R = np.asarray(R); d = dict(mean=float(R.real.mean()), min=float(R.real.min()), max=float(R.real.max()), values=[float(x) for x in R.real])
    if np.iscomplexobj(R): d['mean_imag'] = float(R.imag.mean())
    return d

def control(lam, M, L=230):
    """GR's sign by hand: l psi'' + psi' = -(lam l + M) psi, outgoing complex solution, inward from l = L + 1 (finite differences)"""
    psi = np.zeros(L + 2, complex); p = np.sqrt(lam + M / L); psi[L + 1], psi[L] = np.exp(1j * p * (L + 1)), np.exp(1j * p * L)
    for l in range(L, 1, -1):
        psi[l - 1] = ((2 * l - lam * l - M) * psi[l] - (l + 0.5) * psi[l + 1]) / (l - 0.5)
    return psi[1:]

def exchange_layer(L, lam):
    """gluing words weighted by -1 per exchange (inversion): q-binomial at q = -1, normalised to unit growth"""
    _, a, b = layer(L, lam); a, b = a.astype(int), b.astype(int); n = a + b
    dead = (a % 2 == 1) & (b % 2 == 1); m, k = n // 2, a // 2
    T = np.where(dead, 0.0, np.exp(lnbin(m, k) - n * np.log(2) / 2 - lam * n / 2))
    # growth per layer from the 2 x 2 even/odd block [[2, sqrt2], [sqrt2, 0]] = 1 + sqrt3
    return T / (1 + np.sqrt(3))

def fixed_volume(M, delta, lam=0.0, L=80, A=600, nmax=120):
    """distribution of the number of layers for loops l = 20 -> 20 with total cells A = sum(l1+l2)"""
    T, a, b = layer(L, 0.0); st = np.zeros((L, A + 1)); st[SRC - 1, 0] = 1; out = []
    for _ in range(nmax):
        new = np.zeros_like(st)
        for i in range(L):
            for j in range(L):
                c = i + j + 2
                if c <= A: new[j, c:] += T[i, j] * np.exp(-delta * c / 2 - M) * st[i, :A + 1 - c]
        st = new; out.append(st[SRC - 1, A])
    out = np.array(out); return out / out.sum()

def switch_counts(n):
    """closed (cyclic) words of n cells: count by (number of up cells, number of up/down switches)"""
    c = {}
    for w in itertools.product((0, 1), repeat=n):
        k = (sum(w), sum(w[i] != w[(i + 1) % n] for i in range(n))); c[k] = c.get(k, 0) + 1
    return c

def catalogue(l=100, seed=20261225, nrand=2000, npt=4096):
    d = np.arange(-l + 1, 3 * l); w = np.exp(lnbin(2 * l + d, l) - (2 * l + d + 1) * np.log(2.0))
    p = 2 * np.pi * np.arange(npt) / npt; E = np.exp(1j * np.outer(p, d))
    def look(s):
        ws = s * w; S = E @ ws
        def k_at(q):
            e = ws * np.exp(1j * q * d); m0, m1, m2 = e.sum(), (d * e).sum(), (d * d * e).sum()
            return float(((m2 / m0) - (m1 / m0) ** 2).real / (2 * l))       # -(1/2l) Re d^2 ln S / dp^2
        i = int(np.argmax(np.abs(S))); q = p[i]; h = p[1]                     # refine the maximum
        for _ in range(60):
            qs = q + np.array([-h, 0, h]); v = [abs((ws * np.exp(1j * x * d)).sum()) for x in qs]; q = qs[int(np.argmax(v))]; h /= 1.6
        return k_at(0.0), k_at(q), float(abs(S[0]) / abs((ws * np.exp(1j * q * d)).sum()))
    out = {}
    per = [(P, bits) for P in range(2, 9) for bits in itertools.product((1, -1), repeat=P)]
    rng = np.random.default_rng(seed)
    sets = dict(periodic=[np.array(b)[d % P] for P, b in per], random=[rng.choice((1, -1), len(d)) for _ in range(nrand)])
    for name, S in sets.items():
        r = np.array([look(s) for s in S]); neg = r[:, 0] < 0
        out[name] = dict(n=len(r), frac_neg_at_zero=float(neg.mean()), n_neg_at_dominant=int((r[:, 1] < -1e-6).sum()),
                         min_k_dominant=float(r[:, 1].min()), max_ratio_S0_over_max_when_neg=float(r[neg, 2].max()) if neg.any() else None,
                         median_ratio_when_neg=float(np.median(r[neg, 2])) if neg.any() else None)
        if name == 'periodic':
            idx = np.where(neg)[0]; idx = idx[np.argsort(-r[idx, 2])][:8]
            out['periodic_best'] = [dict(period=per[i][0], signs=''.join('+' if x > 0 else '-' for x in per[i][1]), k0=float(r[i, 0]), ratio=float(r[i, 2])) for i in idx]
    return out

def main():
    t0 = time.time(); res = dict(arms={})
    for lam in LAMS:
        o = {}
        o['C_control'] = summary(response(lambda M: control(lam, M)))
        for L in (600, 900):
            T, a, b = layer(L, lam); tag = '' if L == 600 else '_L900'
            RA = response(lambda M: column(T, np.exp(-M))); o['A' + tag] = summary(RA)
            if L == 600:
                y = np.log(np.abs(RA / READ)); o['A_dust_slope'] = float(np.polyfit(np.log(READ), y, 1)[0])
                TB = (T * (a + b) / a).T                                     # columns: psi(l2) = sum_l1 T(l1 -> l2) psi(l1)
                o['B'] = summary(response(lambda M: column(TB, np.exp(-M) / 2)))
                for x in (0.5, 1.0): o[f'D1_a{x}'] = summary(response(lambda M: column((1 + x) * np.eye(L) - x * T, np.exp(-M))))
                o['D2_inverse'] = summary(response(lambda M: column(T, np.exp(M))))   # e^-M T0^-1 psi = psi  <=>  e^M T0 psi = psi
                TX = exchange_layer(L, lam); o['D3_exchange'] = summary(response(lambda M: column(TX, np.exp(-M)), step=2))
                for be in (2.0, -2.0):
                    TP = T * np.exp(1j * be * (a - b) ** 2 / (2 * (a + b))) * np.sqrt(1 - 1j * be)
                    o[f'D5_beta{be:+.0f}_realmatter'] = summary(response(lambda M: column(TP, np.exp(-M))))
                    o[f'D5_beta{be:+.0f}_phasematter'] = summary(response(lambda M: column(TP, np.exp(-1j * M))))
        res['arms'][f'lam{lam}'] = o
        for k, v in o.items(): print(lam, k, v if isinstance(v, float) else {q: round(v[q], 4) for q in v if q != 'values'}, flush=True)
    base, off, mat = fixed_volume(0, 0), fixed_volume(0, 0.01), fixed_volume(0.1, 0)
    res['F3'] = dict(offset_maxdiff=float(np.abs(base - off).max()), matter_maxdiff=float(np.abs(base - mat).max()),
                     mean_layers=[float((np.arange(1, 121) * x).sum()) for x in (base, off, mat)], tail_last=float(base[-1]))
    res['S4'] = {str(n): dict(odd_switch_words=sum(v for (u, s), v in switch_counts(n).items() if s % 2)) for n in (6, 9, 12, 15)}
    res['S6'] = catalogue()
    print(res['F3'], res['S4'], json.dumps(res['S6'], indent=1))
    res['wall_s'] = round(time.time() - t0, 1); res['platform'] = dict(python=platform.python_version(), numpy=np.__version__, machine=platform.platform())
    Path('results/EX-GC191').mkdir(parents=True, exist_ok=True)
    Path('results/EX-GC191/EX-GC191_results.json').write_text(json.dumps(res, indent=1)); print('wall', res['wall_s'])

if __name__ == '__main__': main()
