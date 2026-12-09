"""EX-GC132 scorer (forecasts frozen in spec/EX-GC132_plan.md, f8adfed) -> results/EX-GC132/EX-GC132_results.json.
Builds the PV-balanced O(p^2) kernel K = alpha k^2 + beta Q^2 + gamma k Q in the x-t plane from the raw records, then
applies the Stage 0 measures (src/exgc132_stage0.py) unchanged. CVM, our construction."""
import json, os, sys
from pathlib import Path
import numpy as np
sys.path.insert(0, str(Path(__file__).resolve().parent))
import exgc132_stage0 as S0
from exgc104 import tt_basis, DIRS
ROOT = Path(__file__).resolve().parents[1]; OUT = ROOT / 'results/EX-GC132'
REC = Path(os.environ.get('GC132_REC', OUT / 'records')); R124 = ROOT / 'results/EX-GC124/records'
BASE = (0.1, 0.2, 0.3, 0.4, 0.5, 0.6); PHYS = BASE[:3]; PV = BASE[3:]; MU1 = 0.1; S2 = np.sqrt(0.5)
SIG = [2, 1, 0, 3, 5, 4, 6, 7]                                    # x <-> t relabelling of the 8 tensors
PAIRS = [(a, b) for a in range(4) for b in range(a, 4)] + [(4, 4), (4, 5), (5, 5), (6, 6), (7, 7)]
k6 = lambda v: round(float(v), 6)
RECS = {}
for d in (REC,):
    for p in d.glob('*.json'):
        r = json.loads(p.read_text()); RECS[(r['kind'], k6(r['m']), r['L'], r['label'])] = r


def weights():
    A = np.array([[m ** e for m in PV] for e in (0, 2, 4)]); b = -np.array([sum(f ** e for f in PHYS) for e in (0, 2, 4)])
    return [(m, 1.0) for m in PHYS] + list(zip(PV, np.linalg.solve(A, b)))


def E(i, j):
    e = np.zeros((4, 4)); e[i, j] = e[j, i] = 1.0; return e / np.linalg.norm(e)


X_, Y_, Z_, T_ = 0, 1, 2, 3
ES = [E(T_, T_), E(X_, T_), E(X_, X_), (E(Y_, Y_) + E(Z_, Z_)) * S2, E(Y_, T_), E(X_, Y_), (E(Y_, Y_) - E(Z_, Z_)) * S2, E(Y_, Z_)]
ES10 = ES + [E(Z_, T_), E(X_, Z_)]


def sym8(P):
    P = np.array(P); M = np.zeros((8, 8))
    for a, b in PAIRS: M[a, b] = M[b, a] = P[a][b] if P[a][b] != 0 or a == b else P[b][a]
    return M


def uni_inv(m, L):
    if L == 28:
        g = lambda k: json.loads((R124 / f"uni_m{m:.6f}_L28_Q0.000000_{k}.json").read_text())['resp']['Pi']
    else:
        g = lambda k: RECS[('uni', k6(m), L, k)]['resp']['Pi']
    a = g('xx'); b = (g('xxyy') - 2 * a) / 2; c = g('xy') / 2
    def B(e, f):
        de, df = np.diag(e), np.diag(f); off = ~np.eye(4, dtype=bool)
        return a * (de * df).sum() + b * np.outer(de, df)[off].sum() + c * (e * f)[off].sum()
    return np.array([[B(e, f) for f in ES] for e in ES])


def kern(kind, s, L, Lu=None):
    q = 0.1 * MU1 * s; pq = 2 * q if kind == 'ax2' else q; K = 0
    for m0, w in weights():
        m = m0 * s; r = RECS.get((kind, k6(m), L, 'B'))
        if r is None: return None
        K = K + w * (sym8(r['resp']['P']) - uni_inv(m, Lu or L)) / pq ** 2
    return K


def coeffs(s, L, kind_ax='ax', L_ax=None, L_dg=None):
    b = kern(kind_ax, s, L_ax or L); d = kern('dg', s, L_dg or L)
    if b is None or d is None: return None
    a = b[np.ix_(SIG, SIG)]
    if kind_ax != 'ax' or (L_ax and L_ax != (L_dg or L)):          # variants: gamma from the reference kernel
        b0 = kern('ax', s, L_dg or L); a0 = b0[np.ix_(SIG, SIG)]; g = 2 * d - a0 - b0
    else: g = 2 * d - a - b
    return a, b, g * GMASK


TPAR = np.array([0, 1, 0, 0, 1, 0, 0, 0])                         # t-reflection parity of the 8 tensors
GMASK = (TPAR[:, None] != TPAR[None, :]).astype(float)            # k Q terms only between opposite parities (exact)


def gamma_leak(s, L):
    """Diagnostic: the part of 2 K_dg - alpha - beta that the exact t-reflection forbids (finite-q hypercubic terms)."""
    b = kern('ax', s, L); d = kern('dg', s, L)
    if b is None or d is None: return None
    a = b[np.ix_(SIG, SIG)]; g = 2 * d - a - b; return float(np.abs(g * (1 - GMASK)).max() / np.abs(a).max())


def ext10(M):
    N = np.zeros((10, 10)); N[:8, :8] = M; N[8:, 8:] = M[4:6, 4:6]; return N


def make_form(c):
    a, b, g = (ext10(x) for x in c)
    def form(p, h1, h2):
        k, Q = p[0], p[3]; Mp = a * k * k + b * Q * Q + g * k * Q
        c1 = np.array([np.sum(e * h1) for e in ES10]); c2 = np.array([np.sum(e * h2) for e in ES10]); return c1 @ Mp @ c2
    return form


def measures(form):
    out = dict(rho_g=S0.gauge_residual(form))
    newton = S0.TGT(form, 0.0, 'S', 'S1'); out['newton'] = complex(newton).real
    rs = {X: S0.residues(lambda u, X=X: S0.TGT(form, u, X, X), [1j])[0] for X in ('P', 'C')}
    nE = S0.TGT(S0.eh_form, 0.0, 'S', 'S1'); rE = S0.residues(lambda u: S0.TGT(S0.eh_form, u, 'C', 'C'), [1j])[0]
    sgnE = np.sign((rE / 1j).real / nE.real)
    out['G_ratio'] = {X: float(abs(r) / abs(newton) / 2) for X, r in rs.items()}
    out['G_ratio_mean'] = float(np.mean(list(out['G_ratio'].values())))
    out['residue_sign_as_EH'] = {X: bool(np.sign((r / 1j).real / newton.real) == sgnE) for X, r in rs.items()}
    out['speeds'] = {}
    for blk in ('S', 'V', 'P', 'C'):
        v = S0.speeds(form, blk)
        out['speeds'][blk] = dict(v=[[float(x.real), float(x.imag)] for x in v], max_dev=float(max(abs(x - 1) for x in v)) if v else None,
                                  max_imag=float(max(abs(x.imag) for x in v)) if v else None)
    rTT = abs(rs['C'])
    for blk, src, key in (('S', 'S1', 'sum_abs'), ('S', 'S2', 'net_real'), ('V', 'V', 'net_real')):
        z = S0.cluster(S0.det_poly(form, blk)); rr = S0.residues(lambda u: S0.TGT(form, u, blk, src), z); v = [1j * x for x in z]
        out[f'w_{src}'] = dict(sum_abs=float(sum(abs(r) for x, r in zip(v, rr) if x.real > 0) / rTT),
                               net_real=float(sum((r * 1j).real for x, r in zip(v, rr) if abs(x.imag) < 1e-6 and x.real > 0) / rTT))
    return out


def extras(form):
    """Reported only: GC124-style one G and the full unprojected 10 x 10 mode speeds (quadratic eigenproblem)."""
    p = np.array([1.0, 0, 0, 0]); ep = tt_basis(DIRS['100'], 4)['p']; LAPSE = np.diag([-2.0, -2, -2, 2])
    Kp = form(p, ep, ep); KN = form(p, LAPSE, LAPSE)
    return dict(oneG=float(2 * Kp / KN))


def score():
    res = dict(meta=dict(plan='spec/EX-GC132_plan.md', frozen='f8adfed', records=str(REC)))
    g = {}
    # G1 engine identities
    ax = RECS.get(('ax', 0.1, 20, 'B')); axx = RECS.get(('axx', 0.1, 20, 'B')); und = RECS.get(('unid', 0.1, 20, 'B'))
    if ax and axx:
        A = sym8(ax['resp']['P'])[np.ix_(SIG, SIG)]; B = sym8(axx['resp']['P']); g['G1a'] = float(np.abs(A - B).max() / np.abs(B).max())
    if und and ('uni', 0.1, 20, 'xx') in RECS:
        U = uni_inv(0.1, 20); D = sym8(und['resp']['P']); g['G1b'] = float(np.abs(U - D).max() / np.abs(D).max())
    M = {}
    for s, L in ((1.0, 20), (0.5, 28)):
        c = coeffs(s, L)
        if c is None: continue
        f = make_form(c); M[s] = measures(f); M[s].update(extras(f))
        M[s]['eps_N'] = float(c[1][0, 0] / c[0][7, 7])          # amended normalisation: TT (yz) k^2 coefficient
        M[s]['alpha_tt_tt_over_TT'] = float(c[0][0, 0] / c[0][7, 7]); M[s]['gamma_leak'] = gamma_leak(s, L)
    if 1.0 in M:
        tt = M[1.0]['speeds']; g['G1c'] = float(max(abs(tt['P']['max_dev']), abs(tt['C']['max_dev'])))
    # G2 (2q) and G3 (L 24): beta from the variant, gamma from the reference kernel
    for gate, args in (('G2', dict(kind_ax='ax2', L_ax=20, L_dg=20)), ('G3', dict(L_ax=24, L_dg=20))):
        c = coeffs(1.0, 20, **args) if 1.0 in M else None
        if gate == 'G3' and c is not None:
            b = kern('ax', 1.0, 24, 24); a = b[np.ix_(SIG, SIG)]; b0 = kern('ax', 1.0, 20); a0 = b0[np.ix_(SIG, SIG)]; d = kern('dg', 1.0, 20)
            c = (a, b, (2 * d - a0 - b0) * GMASK)
        if c is None: continue
        f = make_form(c); mv = dict(rho_g=S0.gauge_residual(f), eps_N=float(c[1][0, 0] / c[0][7, 7]))
        mv['G_ratio_mean'] = measures(f)['G_ratio_mean']
        ref = M[1.0]; ch = {k: abs(mv[k] - ref[k]) for k in ('rho_g', 'eps_N', 'G_ratio_mean')}
        lim = dict(rho_g=0.02 / 3, eps_N=0.05 / 3, G_ratio_mean=0.05 / 3)
        g[gate] = dict(values=mv, change=ch, limit=lim, ok={k: bool(ch[k] <= lim[k]) for k in ch})
    res['gates'] = g; res['measures'] = {str(k): v for k, v in M.items()}
    ok = lambda key: all(g.get(G, {}).get('ok', {}).get(key, True) for G in ('G2', 'G3')) and all(G in g for G in ('G2', 'G3'))
    def verdict(cond, key):
        if cond is None: return 'not run'
        return ('pass' if cond else 'FAIL') if ok(key) else 'unresolved'
    D = {}
    m1, mh = M.get(1.0), M.get(0.5)
    if m1: D['D1 s=1'] = verdict(abs(m1['G_ratio_mean'] - 1) <= 0.05, 'G_ratio_mean')
    if mh: D['D1 s=1/2'] = verdict(abs(mh['G_ratio_mean'] - 1) <= 0.03, 'G_ratio_mean')
    if m1: D['D2 s=1'] = verdict(abs(m1['eps_N']) <= 0.05, 'eps_N')
    if mh: D['D2 s=1/2'] = verdict(abs(mh['eps_N']) <= 0.02, 'eps_N')
    if m1 and mh: D['D3'] = verdict(mh['rho_g'] <= 0.02 and mh['rho_g'] < m1['rho_g'], 'rho_g')
    for lab, m in (('s=1', m1), ('s=1/2', mh)):
        if not m: continue
        rg = m['rho_g']; sS = m['speeds']['S']['max_dev'] / np.sqrt(rg); sV = m['speeds']['V']['max_dev'] / np.sqrt(rg)
        m['C_S'], m['C_V'] = float(sS), float(sV)
        D[f'D4 {lab}'] = verdict(0.45 <= sS <= 1.61 and 0.27 <= sV <= 1.20, 'rho_g')
        D[f'D5 {lab}'] = verdict(m['w_S1']['sum_abs'] <= 6 * rg and abs(m['w_S2']['net_real']) <= 6 * rg and abs(m['w_V']['net_real']) <= 6 * rg, 'rho_g')
        m['complex_S'] = bool(m['speeds']['S']['max_imag'] > 1e-6); m['complex_V'] = bool(m['speeds']['V']['max_imag'] > 1e-6)
    if m1 and mh: D['D6'] = verdict(mh['speeds']['S']['max_dev'] < m1['speeds']['S']['max_dev'], 'rho_g')
    G1 = g.get('G1a', 1) <= 1e-9 and g.get('G1b', 1) <= 1e-9 and g.get('G1c', 1) <= 1e-6
    res['G1_pass'] = bool(G1); res['scores'] = D
    OUT.mkdir(parents=True, exist_ok=True); (Path(os.environ.get('GC132_OUT', OUT)) / 'EX-GC132_results.json').write_text(json.dumps(res, indent=1, default=float) + '\n')
    print(json.dumps(dict(gates=g, G1_pass=res['G1_pass'], scores=D), indent=1, default=float))
    for k, v in M.items():
        print(k, {kk: v[kk] for kk in ('rho_g', 'eps_N', 'G_ratio_mean', 'oneG', 'C_S', 'C_V', 'complex_S', 'complex_V') if kk in v}, v['speeds']['S']['v'], v['speeds']['V']['v'])


if __name__ == '__main__':
    score()
