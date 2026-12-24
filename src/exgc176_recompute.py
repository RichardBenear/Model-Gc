"""EX-GC176 recomputation (separate path). Part A: dense real-space operators on L = 4 from explicit neighbour lists
(spring Hessian; Wilson-Dirac D0 with explicit gammas), compared with the momentum-space formulas of exgc176a.
Part B: K(q) from the Fourier-harmonic form of the tower sum vs the direct mass sums of exgc176b.
  python src/exgc176_recompute.py  -> results/EX-GC176/recompute.json
"""
import itertools, json, sys
from pathlib import Path
import numpy as np
ROOT = Path(__file__).resolve().parents[1]; sys.path.insert(0, str(ROOT / 'src'))
import exgc176a as A, exgc176b as B  # noqa: E402  (only for the values compared against)
ND = 4; L = 4
s1 = np.array([[0, 1], [1, 0]], complex); s2 = np.array([[0, -1j], [1j, 0]], complex); s3 = np.diag([1, -1]).astype(complex)
G = [np.kron(s1, s) for s in (s1, s2, s3)] + [np.kron(s2, np.eye(2))]
sites = list(itertools.product(range(L), repeat=ND)); idx = {x: i for i, x in enumerate(sites)}; V = len(sites)


def shift(x, n):
    y = tuple((x[i] + int(n[i])) % L for i in range(ND))
    wrap = sum(int((x[i] + int(n[i])) // L) for i in range(ND))   # number of boundary crossings (signed)
    return y, wrap


def spring_F(eps, k2, rule):
    a = A.a_of(eps); H = np.zeros((ND * V, ND * V))
    blist = []
    for mu in range(ND):
        n = np.zeros(ND); n[mu] = 1; blist.append((n, 1.0))
    for mu, nu in itertools.combinations(range(ND), 2):
        for s in (1, -1):
            n = np.zeros(ND); n[mu] = 1; n[nu] = s; blist.append((n, k2))
    for x in sites:
        for n, k in blist:
            y, _ = shift(x, n)
            l = a * n; ll = np.linalg.norm(l); lh = l / ll
            l0 = np.linalg.norm(n) if rule == 'fixed' else ll
            Hb = k * (np.outer(lh, lh) + (1 - l0 / ll) * (np.eye(ND) - np.outer(lh, lh)))
            i, j = idx[x], idx[y]
            for (p, q, s) in ((i, i, 1), (j, j, 1), (i, j, -1), (j, i, -1)):
                H[ND * p:ND * p + ND, ND * q:ND * q + ND] += s * Hb
    ev = np.sort(np.linalg.eigvalsh(H))
    return 0.5 * np.log(ev[ND:]).sum() / V, ev[:ND + 1]


def fermion_F(m, eps):
    a = A.a_of(eps); D = np.zeros((4 * V, 4 * V), complex)
    for x in sites:
        i = idx[x]; D[4 * i:4 * i + 4, 4 * i:4 * i + 4] += (m + sum(1.0 / a)) * np.eye(4)
        for mu in range(ND):
            for sg in (1, -1):
                n = np.zeros(ND); n[mu] = sg; y, wrap = shift(x, n); j = idx[y]; ph = (-1.0) ** wrap  # antiperiodic
                D[4 * i:4 * i + 4, 4 * j:4 * j + 4] += ph * (sg * G[mu] / (2 * a[mu]) - np.eye(4) / (2 * a[mu]))
    sign, ld = np.linalg.slogdet(D)
    return -ld / V


def main():
    out = dict(A=[], B={})
    for eps in (0.0, 0.02):
        for rule, k2 in (('fixed', 2.0), ('relaxed', 1.0)):
            fr, low = spring_F(eps, k2, rule); fm = A.phonon_F(L, eps, k2, rule)[0]
            out['A'].append(dict(kind='spring', eps=eps, rule=rule, k2=k2, real=fr, momentum=fm, rel=abs(fr - fm) / abs(fm),
                                 dropped_modes=[float(v) for v in low[:ND]], next_mode=float(low[ND])))
        for m in (0.3, 0.6):
            fr = fermion_F(m, eps); fm = A.fermion_F(L, m, eps)
            out['A'].append(dict(kind='fermion', eps=eps, m=m, real=fr, momentum=fm, rel=abs(fr - fm) / abs(fm)))
    for r in out['A']:
        print(r)
    # Part B: tower sum as a function of boundary phase phi via its Fourier series in phi (harmonics l*n in k).
    for n in (4, 8):
        h = lambda k: (np.sin(k / 2) ** 2) * np.log(np.sin(k / 2) ** 2) if abs(np.sin(k / 2)) > 0 else 0.0
        M = 4096; kk = 2 * np.pi * (np.arange(M) + 0.5) / M; hv = np.array([h(k) for k in kk])
        ln = np.arange(0, 200)
        c = np.array([np.mean(hv * np.cos(l * n * kk)) for l in ln])  # Fourier coefficients of h at harmonics l*n
        F = lambda phi: n * (c[0] + 2 * sum(c[l] * np.cos(l * phi) for l in ln[1:]))
        rows = []
        for q in (0.0, 0.25, 0.5, 0.75):
            Kf = B.C * (F(np.pi) - F(q * np.pi)); Kd = B.K(n, q)
            rows.append(dict(q=q, K_fourier=Kf, K_direct=Kd, rel=abs(Kf - Kd) / abs(Kd)))
        out['B'][n] = dict(rows=rows, harmonic_c1_c2_c3=[float(c[1]), float(c[2]), float(c[3])])
        print(n, rows, out['B'][n]['harmonic_c1_c2_c3'])
    (ROOT / 'results/EX-GC176/recompute.json').write_text(json.dumps(out, indent=1) + '\n')


if __name__ == '__main__':
    main()
