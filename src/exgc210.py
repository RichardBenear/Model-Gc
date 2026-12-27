"""EX-GC210 desk: which phase differences between two preparations can change observable geometry?
CVM, our construction.   python src/exgc210.py  ->  results/EX-GC210/EX-GC210_results.json
Free fermions on a ring of L sites, H = -sum_x (e^{i A_x} c+_{x+1} c_x + h.c.), half filling, exact Slater states.
Correlation C_xy = <c+_x c_y>.  Bond energy e_x = -2 Re(e^{iA_x} C_{x+1,x}); bond current j_x = 2 Im(e^{iA_x} C_{x+1,x});
both gauge invariant.  Entropy of an interval from the eigenvalues of C restricted to it.  Forecasts P1-P4: explore/LOG.md."""
import sys, json, itertools
from pathlib import Path
import numpy as np
ROOT = Path(__file__).resolve().parents[1]
rng = np.random.default_rng(20261227)


def ham(A):
    L = len(A); h = np.zeros((L, L), complex)
    for x in range(L):
        y = (x + 1) % L; h[y, x] += -np.exp(1j * A[x]); h[x, y] += -np.exp(-1j * A[x])
    return h


def gs_corr(A, N):
    w, v = np.linalg.eigh(ham(A))
    assert w[N] - w[N - 1] > 1e-9, 'degenerate ground state'
    V = v[:, :N]; return V.conj() @ V.T          # C_xy = sum_n conj(v_x) v_y


def bonds(C, A):
    L = len(A); z = np.array([np.exp(1j * A[x]) * C[(x + 1) % L, x] for x in range(L)])
    return -2 * z.real, 2 * z.imag


def ent(C, sites):
    nu = np.clip(np.linalg.eigvalsh(C[np.ix_(sites, sites)]).real, 1e-15, 1 - 1e-15)
    return float(-(nu * np.log(nu) + (1 - nu) * np.log(1 - nu)).sum())


def all_interval_S(C):
    L = len(C); return np.array([[ent(C, [(a + i) % L for i in range(l)]) for l in range(1, L)] for a in range(L)])


def P1(L=18, Phi=np.pi / 2):
    N = L // 2; A = np.full(L, Phi / L); chi = rng.uniform(0, 2 * np.pi, L)
    A2 = A + np.roll(chi, -1) - chi                 # A_x + chi_{x+1} - chi_x, same flux
    C1, C2 = gs_corr(A, N), gs_corr(A2, N)
    (e1, j1), (e2, j2) = bonds(C1, A), bonds(C2, A2)
    S1, S2 = all_interval_S(C1), all_interval_S(C2)
    d = dict(energy=float(abs(e1 - e2).max()), current=float(abs(j1 - j2).max()), entropy=float(abs(S1 - S2).max()),
             density=float(abs(np.diag(C1) - np.diag(C2)).max()))
    return dict(maxdiff=d, pass_=max(d.values()) < 1e-12)


def P2(L=18, Phi=np.pi / 2):
    """Frozen: a phase gradient e^{i theta x} (single-valued on the ring, theta = 2 pi m / L) with theta chosen to keep
    the bond energy.  Keeping e_x needs theta = -2 arg(w), w = e^{iA} C_{x+1,x}; check whether any allowed m does it.
    Post hoc: the same gradient on a segment only (sites a..b), which the ring permits."""
    N = L // 2; A = np.full(L, Phi / L); C = gs_corr(A, N); e, j = bonds(C, A)
    w = np.exp(1j * A[0]) * C[1, 0]; need = (-2 * np.angle(w)) % (2 * np.pi)
    allowed = 2 * np.pi * np.arange(L) / L
    gap = float(np.min(np.abs((allowed - need + np.pi) % (2 * np.pi) - np.pi)))
    # winding argument: reversing every bond current at fixed bond energy needs sum of phase steps = -2 Phi (mod 2 pi)
    res = dict(arg_w=float(np.angle(w)), Phi_over_L=Phi / L, theta_needed=float(need),
               nearest_allowed_gap=gap, constructible=gap < 1e-12, current=float(j[0]), energy=float(e[0]))
    # post hoc segment version: chi_x = 2 arg(w) * (x - a) for x in [a, b], constant outside, so C_{x+1,x} picks up
    # e^{-2i arg w} on the bonds inside (w -> conj w: same energy, reversed current).  On a ring the phase must come
    # back, so the whole step 2 arg(w) (b - a) is paid on one seam bond (here the bond L-1 -> 0).
    a, b = 3, 11; chi = np.zeros(L)
    for x in range(L):
        chi[x] = 2 * np.angle(w) * (min(max(x, a), b) - a)
    U = np.exp(1j * chi); C2 = (U.conj()[:, None] * C) * U[None, :]      # c_x -> e^{i chi_x} c_x
    e2, j2 = bonds(C2, A)
    inside = list(range(a, b)); seam = L - 1; outside = [x for x in range(L) if x not in inside and x != seam]
    S1, S2 = all_interval_S(C), all_interval_S(C2)
    res['segment'] = dict(sites=[a, b], energy_inside_maxdiff=float(abs(e2 - e)[inside].max()),
                          current_inside_reversal_maxdiff=float(abs(j2 + j)[inside].max()),
                          bonds_changed_outside=float(max(abs(e2 - e)[outside].max(), abs(j2 - j)[outside].max())),
                          seam_energy_change=float(e2[seam] - e[seam]), seam_current=float(j2[seam]),
                          entropy_maxdiff=float(abs(S1 - S2).max()), density_maxdiff=float(abs(np.diag(C2) - np.diag(C)).max()),
                          current_left_of_a=float(j2[a - 1]), current_inside=float(j2[a]), current_right_of_b=float(j2[b]),
                          charge_rate_at_a=float(j2[a - 1] - j2[a]), charge_rate_at_b=float(j2[b - 1] - j2[b]))
    return res


def P3(Ls=(18, 34, 66, 130, 258), Phi=np.pi / 2):
    out = {}
    for L in Ls:
        N = L // 2; A1 = np.full(L, Phi / L); A0 = np.zeros(L)
        C1, C0 = gs_corr(A1, N), gs_corr(A0, N)
        e1, _ = bonds(C1, A1); e0, _ = bonds(C0, A0)
        half = list(range(L // 2))
        out[L] = dict(de_bond=float(e1.mean() - e0.mean()), de_spread=float(e1.std()),
                      dS_half=ent(C1, half) - ent(C0, half))
    L = np.array(Ls, float); y = np.abs([out[l]['de_bond'] for l in Ls])
    p = float(np.polyfit(np.log(L), np.log(y), 1)[0])
    dS = max(abs(out[l]['dS_half']) for l in Ls)
    return dict(points={str(k): v for k, v in out.items()}, exponent=p, max_abs_dS_half=dS,
                pass_exponent=abs(p + 2) <= 0.1, pass_entropy_changes=dS > 1e-12,
                pass_=abs(p + 2) <= 0.1 and dS > 1e-12)


def slater(L, occ):
    k = 2 * np.pi * np.array(sorted(occ)) / L; x = np.arange(L)
    V = np.exp(1j * np.outer(x, k)) / np.sqrt(L); return V.conj() @ V.T


def P4(L=24, N=12):
    trip = lambda a: {a % L, (a + L // 3) % L, (a + 2 * L // 3) % L}
    found = None
    for rest in itertools.combinations([m for m in range(L) if m not in trip(0)], N - 3):
        S = set(rest) | trip(0)
        for a in range(1, L // 3):
            if not (trip(a) & S):
                found = (sorted(S), a); break
        if found: break
    S, a = found; S2 = sorted((set(S) - trip(0)) | trip(a))
    C1, C2 = slater(L, S), slater(L, S2); A = np.zeros(L)
    (e1, j1), (e2, j2) = bonds(C1, A), bonds(C2, A)
    r = np.arange(L); nc1 = -np.abs(C1[0, r]) ** 2; nc2 = -np.abs(C2[0, r]) ** 2      # <n0 nr>_c, r != 0
    nc1[0] = nc2[0] = 0
    half = list(range(L // 2))
    return dict(occ1=S, occ2=S2, density_maxdiff=float(abs(np.diag(C1) - np.diag(C2)).max()),
                energy_maxdiff=float(abs(e1 - e2).max()), current_maxdiff=float(abs(j1 - j2).max()),
                corr_maxdiff=float(abs(nc1 - nc2).max()), corr_maxdiff_at_r=int(np.argmax(abs(nc1 - nc2))),
                dS_half=ent(C1, half) - ent(C2, half),
                pass_=max(abs(np.diag(C1) - np.diag(C2)).max(), abs(e1 - e2).max(), abs(j1 - j2).max()) < 1e-12
                and abs(nc1 - nc2).max() > 1e-3 and abs(ent(C1, half) - ent(C2, half)) > 1e-3)


def main(out=ROOT / 'results/EX-GC210/EX-GC210_results.json'):
    R = dict(P1=P1(), P2=P2(), P3=P3(), P4=P4())
    Path(out).write_text(json.dumps(R, indent=1)); print(json.dumps(R, indent=1))


if __name__ == '__main__':
    main(*sys.argv[1:])
