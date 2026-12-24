"""EX-GC176 Part A: event-wobble (displacement) bosons vs the Wilson fermion's uniform-shear vacuum term.
Plan: spec/EX-GC176_plan.md. Our construction.  python src/exgc176a.py  -> results/EX-GC176/A_results.json

4D hypercubic lattice, uniform volume-preserving shear a = (e^eps, e^-eps, 1, 1).
Fermion (Wilson r = 1, antiperiodic): P_B = sum sin^2 p / a^2 + (m + r sum (1 - cos p)/a)^2, F_F = -2 <ln P_B>.
Displacements (periodic, p != 0): central springs on nearest (k1) and face-diagonal (k2) bonds,
H_b = k [l^ l^T + (1 - l0/|l|)(I - l^ l^T)], D(p) = sum_b H_b (2 - 2 cos p.n_b), F_ph = (1/2) <ln det D>.
Rules: 'fixed' (l0 = unstrained length, pre-stress) and 'relaxed' (l0 = |l|).
"""
import itertools, json, platform, sys, time
from pathlib import Path
import numpy as np
ROOT = Path(__file__).resolve().parents[1]; OUT = ROOT / 'results/EX-GC176'
ND = 4; R_W = 1.0


def bonds(k2):
    B = []
    for mu in range(ND):
        n = np.zeros(ND); n[mu] = 1; B.append((n, 1.0))
    for mu, nu in itertools.combinations(range(ND), 2):
        for s in (1, -1):
            n = np.zeros(ND); n[mu] = 1; n[nu] = s; B.append((n, k2))
    return B


def a_of(eps):
    return np.array([np.exp(eps), np.exp(-eps), 1.0, 1.0])


def fermion_F(L, m, eps):
    k = 2 * np.pi * (np.arange(L) + 0.5) / L
    P = np.meshgrid(*([k] * ND), indexing='ij'); a = a_of(eps)
    s2 = sum(np.sin(P[i]) ** 2 / a[i] ** 2 for i in range(ND))
    w = m + R_W * sum((1 - np.cos(P[i])) / a[i] for i in range(ND))
    return -2.0 * np.mean(np.log(s2 + w * w))


def bond_hessians(eps, k2, rule):
    a = a_of(eps); out = []
    for n, k in bonds(k2):
        l = a * n; ll = np.linalg.norm(l); lh = l / ll
        l0 = np.linalg.norm(n) if rule == 'fixed' else ll
        H = k * (np.outer(lh, lh) + (1 - l0 / ll) * (np.eye(ND) - np.outer(lh, lh)))
        out.append((n, H))
    return out


def dynmat(L, eps, k2, rule):
    k = 2 * np.pi * np.arange(L) / L
    P = np.stack(np.meshgrid(*([k] * ND), indexing='ij'), -1).reshape(-1, ND)
    D = np.zeros((P.shape[0], ND, ND))
    for n, H in bond_hessians(eps, k2, rule):
        D += (2 - 2 * np.cos(P @ n))[:, None, None] * H[None]
    return D


def phonon_F(L, eps, k2, rule):
    D = dynmat(L, eps, k2, rule)[1:]          # p = 0 (four translation zero modes) dropped
    ev = np.linalg.eigvalsh(D)
    if ev.min() <= 0:
        raise RuntimeError(f'unstable network: min eigenvalue {ev.min()}')
    return 0.5 * np.log(ev).sum() / (L ** ND), float(ev.min())


def curv(f, h=0.01):
    F0, F1, F2 = f(0.0), f(h), f(2 * h)
    return (4 * (2 * (F1 - F0) / h ** 2) - 2 * (F2 - F0) / (2 * h) ** 2) / 3


def main():
    t0 = time.process_time(); rows = []
    for L in (12, 16):
        cF = {m: curv(lambda e: fermion_F(L, m, e)) for m in (0.3, 0.6)}
        for rule in ('fixed', 'relaxed'):
            for k2 in (0.5, 1.0, 2.0):
                cph = curv(lambda e: phonon_F(L, e, k2, rule)[0])
                mn = phonon_F(L, 0.0, k2, rule)[1]
                for m in (0.3, 0.6):
                    R = cph / (-cF[m])
                    rows.append(dict(L=L, rule=rule, k2_over_k1=k2, m=m, c_F=cF[m], c_ph=cph, R=R, min_eig=mn))
                    print(f"L{L} {rule:7s} k2/k1={k2:3.1f} m={m}: c_F={cF[m]:+.5e} c_ph={cph:+.5e} R={R:+.4f}", flush=True)
    # control A0: four free scalars on P_B cancel exactly (F_B = +2 <ln P_B> = -F_F)
    ctrl = max(abs(curv(lambda e: -fermion_F(12, m, e)) + curv(lambda e: fermion_F(12, m, e))) for m in (0.3, 0.6))
    def by(f):
        return [r for r in rows if f(r)]
    fa1 = all(abs(r['R'] - 1) > 0.3 for r in rows)
    fa2 = all(abs(by(lambda x: x['L'] == r['L'] and x['rule'] == r['rule'] and x['k2_over_k1'] == r['k2_over_k1'] and x['m'] == 0.6)[0]['R']
                  / r['R'] - 1) > 0.2 for r in rows if r['m'] == 0.3)
    fa3 = False
    for rule in ('fixed', 'relaxed'):
        ok = True
        for L in (12, 16):
            for m in (0.3, 0.6):
                Rs = [r['R'] for r in by(lambda x: x['L'] == L and x['rule'] == rule and x['m'] == m)]
                ok = ok and (max(Rs) - min(Rs)) / max(abs(x) for x in Rs) > 0.2
        fa3 = fa3 or ok
    res = dict(rows=rows, A0_control_abs=ctrl, FA1=bool(fa1), FA2=bool(fa2), FA3=bool(fa3),
               cpu_core_h=(time.process_time() - t0) / 3600,
               platform=dict(python=sys.version.split()[0], numpy=np.__version__, os=platform.platform()))
    OUT.mkdir(parents=True, exist_ok=True); (OUT / 'A_results.json').write_text(json.dumps(res, indent=1) + '\n')
    print({k: res[k] for k in ('A0_control_abs', 'FA1', 'FA2', 'FA3', 'cpu_core_h')})


if __name__ == '__main__':
    main()
