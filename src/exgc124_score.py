"""EX-GC124 scorer (frozen predictions in spec/EX-GC124_plan.md) -> results/EX-GC124/EX-GC124_results.json.
s = 1 values come from GC118 (registered m_g/mu = 2.98, F(0) = 3.096e-4, one G 0.2447, [111]x speed 0.982).
CVM, our construction."""
import json, sys
from pathlib import Path
import numpy as np
sys.path.insert(0, str(Path(__file__).resolve().parent))
from exgc104 import tt_basis, DIRS
from exgc124 import BASE, S_HALF, S_RT, NQ, KB, QB3, MU1
ROOT = Path(__file__).resolve().parents[1]; OUT = ROOT / 'results/EX-GC124'; k6 = lambda v: round(v, 6)
REC = {(r['kind'], k6(r['m']), r['L'], k6(r['Q']), r['label']): r for r in (json.loads(p.read_text()) for p in (OUT / 'records').glob('*.json'))}
G118 = json.loads((ROOT / 'results/EX-GC118/EX-GC118_results.json').read_text())
PHYS = (0.1, 0.2, 0.3)
COND = dict(c0=lambda m: m ** 0, c2=lambda m: m ** 2, c4=lambda m: m ** 4, c4l=lambda m: m ** 4 * np.log(m ** 2), c6=lambda m: m ** 6)
DES = dict(A=((0.4, 0.5, 0.6), ('c0', 'c2', 'c4')), M6=((0.4, 0.5, 0.6, 0.7), ('c0', 'c2', 'c4', 'c6')), M4ln=((0.4, 0.5, 0.6, 0.7), ('c0', 'c2', 'c4', 'c4l')))


def weights(d):
    M, cs = DES[d]; A = np.array([[COND[c](m) for m in M] for c in cs]); b = -np.array([sum(COND[c](f) for f in PHYS) for c in cs])
    return [(m, 1.0) for m in PHYS] + list(zip(M, np.linalg.solve(A, b)))            # base masses; scale-invariant weights


def get(kind, m, L, Q, lab):
    r = REC.get((kind, k6(m), L, k6(Q), lab)); return None if r is None else r['resp']['Pi']


def from_inv(Qd, e):
    a = Qd['xx']; b = (Qd['xxyy'] - 2 * a) / 2; c = Qd['xy'] / 2; e = np.asarray(e)[:3, :3]; de = np.diag(e); off = ~np.eye(3, dtype=bool)
    return a * (de * de).sum() + b * (np.outer(de, de)[off]).sum() + c * (e * e)[off].sum()


def mg(d, s, L):
    q = 0.1 * MU1 * s; qh = 4 * np.sin(q / 2) ** 2; mu = MU1 * s; P0 = F0 = 0.0
    for m0, w in weights(d):
        u, t = get('uni', m0 * s, L, 0, 'xy'), get('tim', m0 * s, L, q, 'xy')
        if u is None or t is None: return None
        P0 += w * u / 2; F0 += w * (t - u) / 2 / qh
    return dict(Pi0=P0, F0=F0, F0_over_s2=F0 / s ** 2, sign='tachyonic' if P0 < 0 else 'normal', mg_over_mu=float(np.sqrt(abs(P0) / F0) / mu) if F0 > 0 else None)


def cov(s, L):
    q = 0.1 * MU1 * s; e = tt_basis(DIRS['100'], 4)['p']; e1 = tt_basis(DIRS['111'], 4)['x']; Kp = KN = kt = ks = 0.0
    for m0, w in weights('A'):
        m = m0 * s; U = {k: get('uni', m, L, 0, k) for k in ('xx', 'xxyy', 'xy')}; T = {k: get('tim', m, L, q, k) for k in ('xx', 'xxyy', 'xy')}
        lx, lu, sp = get('lapse', m, L, q, 'x'), get('lapse', m, L, 0, 'uni'), get('spa', m, L, q, '111_x')
        if None in (*U.values(), *T.values(), lx, lu, sp): return None
        Kp += w * (from_inv(T, e) - from_inv(U, e)) / q ** 2; KN += w * (lx - lu) / q ** 2
        kt += w * (from_inv(T, e1) - from_inv(U, e1)) / q ** 2; ks += w * (sp - from_inv(U, e1)) / q ** 2
    return dict(K_plus=Kp, K_N=KN, oneG=2 * Kp / KN, speed_111x=float(np.sqrt(ks / kt)) if ks > 0 and kt > 0 else None)


res = {}
# ---------------- Part A ----------------
mg1 = G118['P2']['m_g_over_mu_if_tachyonic']; F01 = G118['P2']['F0']
A = {d: {'s=1/2 L28': mg(d, S_HALF, 28), 's=1/2 L32': mg(d, S_HALF, 32), 's=1/sqrt2 L24': mg(d, S_RT, 24)} for d in DES}
A['A']['s=1 GC118'] = dict(mg_over_mu=mg1, F0=F01)
h, g, rt = A['A']['s=1/2 L28'], A['A']['s=1/2 L32'], A['A']['s=1/sqrt2 L24']
S1 = dict(Pi0_change=h and g and abs(g['Pi0'] / h['Pi0'] - 1), F0_change=h and g and abs(g['F0'] / h['F0'] - 1))
S1['pass'] = bool(h and g and S1['Pi0_change'] <= 0.02 and S1['F0_change'] <= 0.02)
A1 = dict(s1=mg1, s_rt=rt and rt['mg_over_mu'], s_half=h and h['mg_over_mu'], bound=0.75 * 2.98)
A1['pass'] = bool(h and rt and h['mg_over_mu'] is not None and rt['mg_over_mu'] is not None and h['mg_over_mu'] <= 0.75 * 2.98 and h['mg_over_mu'] < rt['mg_over_mu'] < mg1)
if A1['s_half'] and A1['s_rt']:
    sl = np.polyfit(np.log([1, S_RT, S_HALF]), np.log([mg1, A1['s_rt'], A1['s_half']]), 1)[0]
    A2 = dict(slope=float(sl), pass_=bool(0.5 <= sl <= 1.5))
    A2['extrap_note'] = 'm_g/mu -> 0 as s -> 0 if slope > 0'
else: A2 = dict(slope=None, pass_=False)
A3 = dict(F0_over_s2=h and h['F0_over_s2'], ref=3.096e-4); A3['pass'] = bool(h and abs(h['F0_over_s2'] / 3.096e-4 - 1) <= 0.05)
C = cov(S_HALF, 28); A4 = dict(cov=C, ref_oneG_dev=0.0053, ref_speed_dev=0.018)
A4['pass'] = bool(C and C['speed_111x'] and abs(C['oneG'] - 0.25) < 0.0053 and abs(C['speed_111x'] - 1) < 0.018)
res['A'] = dict(designs=A, S1=S1, A1=A1, A2=A2, A3=A3, A4=A4)

# ---------------- Part B ----------------
SER = [(0.1, 'xy_s1'), (0.1, 'p_s1'), (0.2, 'xy_s1'), (0.3, 'xy_s1'), (0.1, 'xy_s0')]
TAU = list(range(0, 21, 2)); WIN = list(range(4, 21, 2))


def corr(m, lab, L=20, step=1):
    v = [get('ct', m, L, 2 * np.pi * n / NQ, lab) for n in range(NQ // 2 + 1)]
    if None in v: return None
    v = np.array(v[::step]); return np.fft.irfft(v, n=NQ // step)


B = {}
for m, lab in SER:
    c, c32 = corr(m, lab), corr(m, lab, step=2)
    if c is None: B[f'{m}_{lab}'] = None; continue
    H = np.array([[c[4 + 2 * i + 2 * j] for j in range(4)] for i in range(4)])
    B[f'{m}_{lab}'] = dict(C={t: float(c[t]) for t in TAU}, signs=[int(np.sign(c[t])) for t in WIN],
                           quad_change=max(abs(c32[t] / c[t] - 1) for t in TAU), H=H.tolist(),
                           Eeff={t: float(0.5 * np.log(c[t] / c[t + 2])) if c[t] * c[t + 2] > 0 else None for t in WIN[:-1]})
ref = B.get('0.1_xy_s1')
gate5 = []
for n in (2, 6, 12, 20, 32):
    a, b = get('ct', 0.1, 20, 2 * np.pi * n / NQ, 'xy_s1'), get('ct', 0.1, 24, 2 * np.pi * n / NQ, 'xy_s1')
    gate5.append(None if a is None or b is None else abs(b / a - 1))
S2 = dict(quad=max((v['quad_change'] for v in B.values() if v), default=None), grid=gate5)
S2['pass'] = bool(all(B.values()) and S2['quad'] <= 0.01 and None not in gate5 and max(gate5) <= 0.005)
s0 = ref and ref['signs'][0]
B1 = dict(spin_sign=s0, hodge_signs=B['0.1_xy_s0'] and B['0.1_xy_s0']['signs'])
B1['pass'] = bool(ref and B['0.1_xy_s0'] and all(x == -s0 for x in B['0.1_xy_s0']['signs']))
B2 = {}
for k in ('0.1_xy_s1', '0.1_p_s1', '0.2_xy_s1', '0.3_xy_s1'):
    v = B[k]
    if not v: B2[k] = None; continue
    ev = np.linalg.eigvalsh(v['signs'][0] * np.array(v['H'])); B2[k] = dict(one_sign=len(set(v['signs'])) == 1, eig_min_rel=float(ev[0] / ev[-1]))
B2['pass'] = bool(all(B2[k] and B2[k]['one_sign'] and B2[k]['eig_min_rel'] >= -1e-3 for k in list(B2)))
# B3
F0sign = 1.0 if F01 > 0 else -1.0; WMAX = 1.8 * MU1; YMIN = -4 * np.sinh(WMAX / 2) ** 2; B3 = {}
for d in ('100', '111'):
    for pol in ('p', 'x'):
        lab = f'{d}_{pol}'; ys, Ds = [], []
        for x in QB3:
            Q = x * MU1; v = [get('b3', m, 20, Q, lab) for m, _ in weights('A')]; u = [get('b3u', m, 20, 0, lab) for m, _ in weights('A')]
            if None in v or None in u: break
            ys.append(4 * np.sin(Q / 2) ** 2); Ds.append(sum(w * (a - b) for (m, w), a, b in zip(weights('A'), v, u)) / 2)
        if len(ys) < 5: B3[lab] = None; continue
        p = np.poly1d(np.polyfit(ys, Ds, 4)); rr = [z.real for z in p.roots if abs(z.imag) < 1e-12 and YMIN <= z.real <= 0]
        if not rr: B3[lab] = dict(roots=[], c=None); continue
        y0 = min(rr, key=lambda z: abs(z + KB ** 2)); w0 = 2 * np.arcsinh(np.sqrt(-y0) / 2)
        B3[lab] = dict(roots_y=rr, omega0=float(w0), c=float(w0 / KB), dDdy=float(np.polyder(p)(y0)), residue_ok=bool(np.sign(np.polyder(p)(y0)) == F0sign),
                       others=[2 * np.arcsinh(np.sqrt(-z) / 2) / MU1 for z in rr if z != y0])
ok = all(B3.values()) and all(v.get('c') for v in B3.values())
B3a = dict(pass_=bool(ok and all(abs(v['c'] - 1) <= 0.03 for v in B3.values())))
B3b = dict(pass_=bool(ok and all(v['residue_ok'] for v in B3.values())))
B3c = dict(pass_=bool(ok and all(not v['others'] for v in B3.values())))
res['B'] = dict(series=B, S2=S2, B1=B1, B2=B2, B3=B3, B3a=B3a, B3b=B3b, B3c=B3c)
used = {p: sum(r['cpu_s'] for r in REC.values() if (r['kind'] in ('ct', 'b3', 'b3u')) == (p == 'B')) / 3600 for p in ('A', 'B')}
res['core_h'] = used; res['n_records'] = len(REC)
(OUT / 'EX-GC124_results.json').write_text(json.dumps(res, indent=1, default=float) + '\n')
print(json.dumps(dict(S1=S1, A1=A1, A2=A2, A3=A3, A4=A4, S2=S2, B1=B1, B2=B2, B3=B3, B3a=B3a, B3b=B3b, B3c=B3c, core_h=used), indent=1, default=float))
