"""EX-GC188 (exploratory screen): which quantity do candidate phase-geometry exchange rules respond to, and does a
small patch of such a vacuum heat up and lose its geometry?  Starting point: Codex's Phase-Geometry Exchange Rule
(relayed by Richard, 2026-12-25), U = e^{-i lam F} e^{-i theta T} R.  CVM project, our construction.

Element: ring of n = 4 sites, spinless fermions, ring hop 1 with a pi twist, onsite m, optional ring nn interaction V.
Contact of each element = its ring site 0.  Plaquette A B C D (cyclic order) with fixed outer edges and one link qubit:
0 = diagonal AC, 1 = diagonal BD.  T = contact hops (amplitude 1) on the existing edges, R = exp(-i tau sum h_X).
Every h_X carries a vacuum shift eps0 x identity (the control).
Rules (generator that multiplies the link flip):
  R1 Codex:      F = |1><0| d1^+ d0 + h.c.,  d0 = (c_A + c_C)/sqrt2, d1 = (c_B + c_D)/sqrt2   (contact site 0)
  R2 difference: X (h_A + h_C - h_B - h_D)
  R3 counted:    X alone (pure link tunnelling); each ring Hamiltonian weighted by its element's degree / 2.5, so matter
                 biases the geometry through the branch-energy difference (nothing about energy is put in the flip)
  R4 absolute:   X sum_X h_X
S1 (one plaquette): flip propensity Gamma = ||G psi||^2 (G = operator multiplying the flip, R1 R2 R4) and branch bias
  Delta = <H_w(1) - H_w(0)> (R3) on states at rest (ring eigenstates), link 0.
S2 (2 x 3 elements, two plaquettes, two link qubits, N 0 and 2): one sweep U = e^{-i lam F2} e^{-i lam F1} e^{-i theta T} R,
  quasienergy spacing ratio, and 2000 sweeps from links 00 with fermions in ring ground modes of elements 0 and 5.
python src/exgc188.py run -> results/EX-GC188/EX-GC188_results.json"""
import os
for k in ('OMP_NUM_THREADS', 'OPENBLAS_NUM_THREADS', 'MKL_NUM_THREADS'): os.environ[k] = '1'
import sys, json, time, itertools
from pathlib import Path
import numpy as np
from scipy.linalg import expm
import scipy.sparse as sp

NR = 4                      # ring sites per element
TAU, THETA = 0.5, 0.5
TWIST = np.pi               # ring twist; registered pi (modes k = (TWIST + 2 pi j)/4, energy m - 2 cos k)
K0 = np.pi / 4              # registered ring ground mode (one of a degenerate pair at TWIST = pi)
PLAN = dict(m_light=2.0, m_heavy=4.0, V_bound=-1.0, eps0=0.7, lam_S2=np.pi / 4, sweeps=2000, avg_from=1000,
            disorder=0.05, seed=20261225, phis=(0.0, np.pi / 2, np.pi))

# ---------------------------------------------------------------- fermion Fock space (bitmask basis, fixed N)
class Fock:
    def __init__(self, M, N):
        self.M, self.N = M, N
        self.states = [sum(1 << i for i in c) for c in itertools.combinations(range(M), N)]
        self.index = {s: k for k, s in enumerate(self.states)}
        self.D = len(self.states)

    def hop(self, i, j):
        """matrix of c_i^+ c_j"""
        r, c, v = [], [], []
        for k, s in enumerate(self.states):
            if i == j:
                if s >> i & 1: r.append(k); c.append(k); v.append(1.0)
                continue
            if not (s >> j & 1) or (s >> i & 1): continue
            lo, hi = min(i, j), max(i, j)
            sign = (-1) ** bin(s & (((1 << hi) - 1) ^ ((1 << (lo + 1)) - 1))).count('1')
            r.append(self.index[(s ^ (1 << j)) | (1 << i)]); c.append(k); v.append(float(sign))
        return sp.csr_matrix((np.array(v, complex), (r, c)), shape=(self.D, self.D))

    def nn(self, i, j):
        return sp.diags(np.array([float((s >> i & 1) and (s >> j & 1)) for s in self.states], complex)).tocsr()

def ring_h(F, e, m, V=0.0, eps0=0.0):
    """ring Hamiltonian of element e: onsite m, hop 1 with pi twist on the closing bond, nn interaction V, eps0 x I"""
    b = NR * e; H = sp.csr_matrix((F.D, F.D), dtype=complex)
    for s in range(NR): H += m * F.hop(b + s, b + s)
    for s in range(NR):
        t = s + 1 if s < NR - 1 else 0; ph = 1.0 if s < NR - 1 else np.exp(-1j * TWIST)   # closing-bond twist
        H += -(ph * F.hop(b + t, b + s) + np.conj(ph) * F.hop(b + s, b + t))
        if V: H += V * F.nn(b + s, b + t)
    return (H + eps0 * sp.identity(F.D, dtype=complex, format='csr')).tocsr()

def mode(e, k=None):
    """single-particle ring plane wave on element e (contact amplitude magnitude 1/2), as a dict mode -> amplitude"""
    k = TWIST / NR if k is None else k
    return {NR * e + s: np.exp(1j * k * s) / np.sqrt(NR) for s in range(NR)}

def build_state(F, orbitals):
    """Slater determinant of the given orbitals (list of dict mode->amp) in Fock space F (N = len(orbitals))"""
    v = np.zeros(F.D, complex)
    if not orbitals: v[F.index[0]] = 1; return v
    for k, s in enumerate(F.states):
        occ = [i for i in range(F.M) if s >> i & 1]
        Mx = np.array([[o.get(i, 0) for i in occ] for o in orbitals])
        v[k] = np.linalg.det(Mx)
    return v / np.linalg.norm(v)

# ---------------------------------------------------------------- S1: one plaquette, elements A B C D = 0 1 2 3
A_, B_, C_, D_ = 0, 1, 2, 3

def s1_ops(N, m, V=0.0, eps0=0.0):
    F = Fock(NR * 4, N)
    h = [ring_h(F, e, m[e], V, eps0) for e in range(4)]
    c0 = [NR * e for e in range(4)]
    d1d0 = 0.5 * sum(F.hop(c0[b], c0[a]) for b in (B_, D_) for a in (A_, C_))   # d1^+ d0
    deg0 = np.array([3, 2, 3, 2]); deg1 = np.array([2, 3, 2, 3])                 # link 0: AC diagonal
    return dict(F=F, h=h, G1=d1d0, G2=h[A_] + h[C_] - h[B_] - h[D_], G4=sum(h),
                dH3=sum((deg1[e] - deg0[e]) / 2.5 * h[e] for e in range(4)))

def s1_measure(ops, psi):
    g = lambda G: float(np.linalg.norm(G @ psi) ** 2)
    return dict(R1_Gamma=g(ops['G1']), R2_Gamma=g(ops['G2']), R4_Gamma=g(ops['G4']),
                R3_Delta=float(np.real(np.vdot(psi, ops['dH3'] @ psi))),
                E=float(np.real(np.vdot(psi, sum(ops['h']) @ psi))))

def run_s1():
    P = PLAN; out = {}
    def case(name, N, m, orbs=None, V=0.0, eps0=0.0, psi_fn=None):
        ops = s1_ops(N, m, V, eps0)
        psi = psi_fn(ops) if psi_fn else build_state(ops['F'], orbs)
        out[name] = s1_measure(ops, psi)
    mL, mH = [P['m_light']] * 4, [P['m_heavy']] * 4
    case('vacuum', 0, mL, [])
    case('light_rest_A', 1, mL, [mode(A_)]); case('heavy_rest_A', 1, mH, [mode(A_)])
    case('uniform_light', 4, mL, [mode(e) for e in range(4)]); case('uniform_heavy', 4, mH, [mode(e) for e in range(4)])
    for phi in P['phis']:
        orb = {**{k: v / np.sqrt(2) for k, v in mode(A_).items()}, **{k: v * np.exp(1j * phi) / np.sqrt(2) for k, v in mode(C_).items()}}
        case(f'phase_AC_{phi:.4f}', 1, mL, [orb])
    for sgn, lab in ((1, 'plus'), (-1, 'minus')):
        orb = {**{k: v / np.sqrt(2) for k, v in mode(A_).items()}, **{k: v * sgn * 1j / np.sqrt(2) for k, v in mode(B_).items()}}
        case(f'momentum_AB_{lab}', 1, mL, [orb])
    # bound pair: ground state of h_A in the 2-fermion sector with ring interaction V (attractive)
    def bound(ops):
        F = ops['F']; idx = [k for k, s in enumerate(F.states) if s & ~((1 << NR) - 1) == 0]   # both fermions in ring A
        hA = ops['h'][A_].toarray()[np.ix_(idx, idx)]; w, U = np.linalg.eigh(hA); psi = np.zeros(F.D, complex); psi[idx] = U[:, 0]
        return psi
    case('bound_pair_A', 2, mL, V=P['V_bound'], psi_fn=bound)
    # free pair in A (same ring, V = 0) for the binding energy
    case('free_pair_A', 2, mL, V=0.0, psi_fn=bound)
    # single excitation with the same total energy as the bound pair: m chosen so that m - sqrt2 = E_pair
    Ep = out['bound_pair_A']['E']; m_eq = Ep + 2 * np.cos(K0)
    case('single_equal_E', 1, [m_eq] * 4, [mode(A_)]); out['single_equal_E']['m'] = float(m_eq)
    # vacuum-energy shift control
    case('vacuum_shift', 0, mL, [], eps0=P['eps0']); case('uniform_light_shift', 4, mL, [mode(e) for e in range(4)], eps0=P['eps0'])
    case('light_rest_A_shift', 1, mL, [mode(A_)], eps0=P['eps0'])
    return out

# ---------------------------------------------------------------- S2: 2 x 3 elements, plaquettes (0,1,4,3) and (1,2,5,4)
EDGES = [(0, 1), (1, 2), (3, 4), (4, 5), (0, 3), (1, 4), (2, 5)]
PLAQ = [(0, 1, 4, 3), (1, 2, 5, 4)]          # A B C D; link 0 = AC diagonal, 1 = BD diagonal

def link_configs():
    return [(a, b) for a in (0, 1) for b in (0, 1)]

def degrees(lk):
    deg = np.zeros(6)
    for x, y in EDGES: deg[x] += 1; deg[y] += 1
    for p, l in zip(PLAQ, lk):
        a, b, c, d = p; x, y = (a, c) if l == 0 else (b, d); deg[x] += 1; deg[y] += 1
    return deg

def s2_build(rule, N, m, lam, order=(0, 1)):
    F = Fock(NR * 6, N); D = F.D; L = link_configs(); nL = len(L)
    h = [ring_h(F, e, m[e]) for e in range(6)]
    hop = lambda x, y: F.hop(NR * x, NR * y) + F.hop(NR * y, NR * x)
    blocks_T, blocks_R = [], []
    for lk in L:
        HT = -sum(hop(x, y) for x, y in EDGES)
        for p, l in zip(PLAQ, lk):
            a, b, c, d = p; HT = HT - (hop(a, c) if l == 0 else hop(b, d))
        blocks_T.append(expm(-1j * THETA * HT.toarray()))
        w = degrees(lk) / 2.5 if rule == 'R3' else np.ones(6)
        blocks_R.append(expm(-1j * TAU * sum(w[e] * h[e] for e in range(6)).toarray()))
    def blockdiag(bl):
        U = np.zeros((nL * D, nL * D), complex)
        for i, b in enumerate(bl): U[i * D:(i + 1) * D, i * D:(i + 1) * D] = b
        return U
    UT, UR = blockdiag(blocks_T), blockdiag(blocks_R)
    UF = []
    for pi_, p in enumerate(PLAQ):
        G = np.zeros((nL * D, nL * D), complex)
        a, b, c, d = p
        d1d0 = (0.5 * sum(F.hop(NR * y, NR * x) for y in (b, d) for x in (a, c))).toarray()
        for i, lk in enumerate(L):
            if lk[pi_] != 0: continue
            j = L.index(tuple(1 if q == pi_ else lk[q] for q in range(2)))
            blk = d1d0 if rule == 'R1' else np.eye(D)
            G[j * D:(j + 1) * D, i * D:(i + 1) * D] += blk; G[i * D:(i + 1) * D, j * D:(j + 1) * D] += blk.conj().T
        UF.append(expm(-1j * lam * G))
    U = UF[order[1]] @ UF[order[0]] @ UT @ UR
    return F, U, L

def spacing_ratio(U):
    ev = np.linalg.eigvals(U); th = np.sort(np.angle(ev)); s = np.diff(np.concatenate([th, [th[0] + 2 * np.pi]]))
    r = np.minimum(s[:-1], s[1:]) / np.maximum(s[:-1], s[1:])
    return float(np.mean(r[np.isfinite(r)])), int(len(ev)), float(np.max(np.abs(np.abs(ev) - 1)))

def s2_evolve(F, U, L, orbs, sweeps, avg_from):
    D = F.D; nL = len(L); psi_f = build_state(F, orbs); psi = np.zeros(nL * D, complex); psi[:D] = psi_f   # links (0,0)
    z1, z2, pur = [], [], []
    for t in range(1, sweeps + 1):
        psi = U @ psi
        if t > avg_from:
            M = psi.reshape(nL, D); rho = M @ M.conj().T           # link-reduced density matrix
            pl = np.real(np.diag(rho))
            z1.append(sum(pl[i] * (1 - 2 * L[i][0]) for i in range(nL))); z2.append(sum(pl[i] * (1 - 2 * L[i][1]) for i in range(nL)))
            pur.append(float(np.real(np.trace(rho @ rho))))
    return dict(Z1=float(np.mean(z1)), Z2=float(np.mean(z2)), absZ_mean=float((abs(np.mean(z1)) + abs(np.mean(z2))) / 2),
                purity=float(np.mean(pur)), norm=float(np.linalg.norm(psi)))

def run_s2():
    P = PLAN; rng = np.random.default_rng(P['seed'])
    m_dis = list(P['m_light'] * (1 + P['disorder'] * rng.uniform(-1, 1, 6))); m_clean = [P['m_light']] * 6
    out = dict(m_disorder=m_dis)
    for rule in ('R1', 'R3'):
        for N in (0, 2):
            for lab, m in (('dis', m_dis), ('clean', m_clean)):
                t0 = time.time(); F, U, L = s2_build(rule, N, m, P['lam_S2'])
                r = spacing_ratio(U) if U.shape[0] > 8 else (None, U.shape[0], None)
                orbs = [] if N == 0 else [mode(0), mode(5)]
                ev = s2_evolve(F, U, L, orbs, P['sweeps'], P['avg_from'])
                F2, U2, _ = s2_build(rule, N, m, P['lam_S2'], order=(1, 0))
                out[f'{rule}_N{N}_{lab}'] = dict(dim=U.shape[0], r=r[0], unitarity_err=r[2], **ev,
                                                 order_dep=float(np.linalg.norm(U - U2, 2)), secs=round(time.time() - t0, 1))
                print(rule, N, lab, out[f'{rule}_N{N}_{lab}'], flush=True)
    return out

def ring_bright_rank(twist):
    """number of single-particle ring modes that ever touch the contact site (Krylov rank from site 0)"""
    H = np.zeros((NR, NR), complex)
    for s_ in range(NR):
        t = (s_ + 1) % NR; ph = 1.0 if s_ < NR - 1 else np.exp(-1j * twist); H[t, s_] += -ph; H[s_, t] += -np.conj(ph)
    K = np.array([np.linalg.matrix_power(H, k)[:, 0] for k in range(NR)]).T
    return int(np.linalg.matrix_rank(K, tol=1e-10))

def run_posthoc():
    """POST HOC (after scoring): S2 failed its chaos forecast; diagnose dark ring modes and rerun S2 at a generic twist."""
    global TWIST
    out = dict(bright_rank_pi=ring_bright_rank(np.pi), bright_rank_08pi=ring_bright_rank(0.8 * np.pi))
    TWIST = 0.8 * np.pi; out['S2_twist_0.8pi'] = run_s2(); TWIST = np.pi
    return out

if __name__ == '__main__':
    if sys.argv[1:] == ['posthoc']:
        res = run_posthoc(); p = Path('results/EX-GC188'); (p / 'EX-GC188_posthoc.json').write_text(json.dumps(res, indent=1))
    if sys.argv[1:] == ['run']:
        t0 = time.time(); res = dict(plan={k: (list(v) if isinstance(v, tuple) else v) for k, v in PLAN.items()})
        res['S1'] = run_s1(); res['S2'] = run_s2(); res['wall_s'] = round(time.time() - t0, 1)
        import platform; res['platform'] = dict(python=platform.python_version(), numpy=np.__version__, machine=platform.platform())
        p = Path('results/EX-GC188'); p.mkdir(parents=True, exist_ok=True)
        (p / 'EX-GC188_results.json').write_text(json.dumps(res, indent=1)); print('wall', res['wall_s'])
