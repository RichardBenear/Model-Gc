"""EX-GC94 Stage A engine: momentum-space linear response of the uniform counted Dirac-Kahler sea (rule G, N = 1).
Fields per unit cell: the vertex rate N and the 8 cell masses m_tau. Returns the vacuum kernel a_hat(q) = d2E/dN dN
and the mixed response P_hat_tau(q) = d2E/dN dm_tau on the full L^3 grid (cubic-symmetry classes, filled by symmetry).
Local operators are extracted by finite differences (Richardson) from exgc93_sea.Sea in a small box.
Our construction; not LaViolette's Model G and not Chain Theory."""
import itertools, math
import numpy as np
import exgc90 as D
import exgc93_sea as S

M0 = 0.2; L0 = 6


def _rel(n, L):                                   # relative coordinate in [-L/2, L/2)
    return ((np.asarray(n) + L // 2) % L) - L // 2


class Local:
    """Local operators around vertex 0, extracted from a small box."""
    def __init__(self, m=M0):
        sea = S.Sea(L0, m); self.m = m; one = np.ones((L0,) * 3); n = sea.n
        cl = D.cells3(L0); self.cR = np.array([_rel(c[0], L0) for c in cl]); self.ct = np.array([D.TI[c[1]] for c in cl])
        self.deg = sea.deg
        H0 = sea.hamiltonian(one)[0]
        # Bloch hopping: rows anchored at vertex 0
        rows = np.where((self.cR == 0).all(1))[0]
        self.hop = [(self.ct[a], self.ct[b], tuple(self.cR[b]), H0[a, b]) for a in rows for b in np.nonzero(H0[a])[0]]
        Hf = lambda N: sea.hamiltonian(N)[0]
        def bump(vs, eps):
            N = one.copy()
            for v, s in vs: N[tuple(np.array(v) % L0)] += s * eps
            return N
        def d1(eps):
            return (Hf(bump([((0, 0, 0), 1)], eps)) - Hf(bump([((0, 0, 0), -1)], eps))) / (2 * eps)
        e1, e2 = 1e-3, 5e-4
        V = (4 * d1(e2) - d1(e1)) / 3; V[np.abs(V) < 1e-13] = 0
        self.VN = [(a, b, V[a, b]) for a, b in zip(*np.nonzero(V))]
        # second derivatives d2H/dN_0 dN_e for e in {-1,0,1}^3
        self.SNN = {}
        for e in itertools.product((-1, 0, 1), repeat=3):
            e = np.array(e)
            def d2(eps):
                if not e.any():
                    return (Hf(bump([((0, 0, 0), 1)], eps)) - 2 * H0 + Hf(bump([((0, 0, 0), -1)], eps))) / eps ** 2
                return (Hf(bump([((0, 0, 0), 1), (e, 1)], eps)) - Hf(bump([((0, 0, 0), 1), (e, -1)], eps))
                        - Hf(bump([((0, 0, 0), -1), (e, 1)], eps)) + Hf(bump([((0, 0, 0), -1), (e, -1)], eps))) / (4 * eps ** 2)
            M = (4 * d2(e2) - d2(e1)) / 3; M[np.abs(M) < 1e-9] = 0
            if np.abs(M).max() > 0: self.SNN[tuple(e)] = [(a, b, M[a, b]) for a, b in zip(*np.nonzero(M))]
        # cell vertex sets (relative), for d r_c / d N_v = r_c / n_c at N = 1
        self.taus = D.TAUS
        # LNO second derivative per vertex is box dependent: computed in Engine

    def cell_has_vertex0(self, e, tau):
        """Does cell anchored at e with type tau contain vertex 0?"""
        return all((-e[i] in ((0, 1) if tau[i] else (0,))) for i in range(3))


class Engine:
    def __init__(self, L, loc=None, m=M0):
        self.L = L; self.loc = loc or Local(m); self.m = m
        p1 = 2 * np.pi * np.arange(L) / L; P = np.stack(np.meshgrid(p1, p1, p1, indexing='ij'), -1).reshape(-1, 3); self.P = P
        self.idx = np.arange(L ** 3).reshape(L, L, L)
        Hp = np.zeros((L ** 3, 8, 8), complex)
        for ta, tb, d, h in self.loc.hop: Hp[:, ta, tb] += h * np.exp(1j * P @ np.array(d))
        Hp = 0.5 * (Hp + np.conj(np.transpose(Hp, (0, 2, 1))))
        self.ev, self.U = np.linalg.eigh(Hp); self.occ = self.ev < 0
        assert (self.occ.sum(1) == 4).all()
        # K^N(p', p) = sum_ab exp(-i p' R_a) V_ab exp(i p R_b) = sum exp(i q R_a) exp(i p (R_b - R_a)) V_ab with p' = p - q
        R = self.loc.cR; t = self.loc.ct
        self.VN = [(t[a], t[b], R[a], R[b] - R[a], v) for a, b, v in self.loc.VN]
        # A2 terms: T_e = sum_p sum_occ u^+ S^{(0,e)}(p,p) u
        def diag_expect(entries):
            Kp = np.zeros((L ** 3, 8, 8), complex)
            for a, b, v in entries:
                Kp[:, t[a], t[b]] += v * np.exp(1j * P @ (R[b] - R[a]))
            Uo = self.U
            val = np.einsum('pin,pij,pjn->pn', np.conj(Uo), Kp, Uo)
            return float(np.real((val * self.occ).sum()))
        self.TNN = {e: diag_expect(ent) for e, ent in self.loc.SNN.items()}
        # mixed A2: d2H/dN_0 dm_(e,tau) = (-1)^k / n_c on cell (e,tau) if vertex 0 in it; expectation = sum_p sum_occ |u_tau|^2
        dens = np.real((np.abs(self.U) ** 2 * self.occ[:, None, :]).sum((0, 2)))      # per cell type, summed over p
        self.TNm = {}
        for it, tau in enumerate(D.TAUS):
            k = sum(tau); nc = 2 ** k
            for e in itertools.product((-1, 0), repeat=3):
                if self.loc.cell_has_vertex0(e, tau):
                    self.TNm[(it, e)] = (-1) ** k / nc * dens[it]
        # LNO second derivative of e(N) = -4 mean_k sqrt(N^4 lam + N^2 m^2), at N = 1 on this L^3 grid
        s2 = 4 * np.sin(p1 / 2) ** 2; lam = (s2[:, None, None] + s2[None, :, None] + s2[None, None, :]).ravel()
        f = lambda N: -4 * np.mean(np.sqrt(N ** 4 * lam + N ** 2 * m ** 2)); h = 1e-3
        d2 = lambda h: (f(1 + h) - 2 * f(1) + f(1 - h)) / h ** 2
        self.e2 = (4 * d2(h / 2) - d2(h)) / 3
        self.lam = lam.reshape(L, L, L)

    def at_q(self, iq):
        """(a_hat(q), P_hat_tau(q) for tau = 0..7) at grid wave vector index triple iq."""
        L = self.L; iq = np.array(iq); q = 2 * np.pi * iq / L
        pm = self.idx[tuple(((np.indices((L, L, L)).reshape(3, -1).T - iq) % L).T)].ravel()  # index of p - q
        Up, Uq = self.U, self.U[pm]; ep, eq = self.ev, self.ev[pm]; op, oq = self.occ, self.occ[pm]
        K = np.zeros((L ** 3, 8, 8), complex)
        for ta, tb, Ra, d, v in self.VN:
            K[:, ta, tb] += v * np.exp(1j * (q @ Ra)) * np.exp(1j * self.P @ d)
        MN = np.einsum('pai,pab,pbj->pij', np.conj(Uq), K, Up)                     # rows: bands at p - q; cols: bands at p
        den = eq[:, :, None] - ep[:, None, :]
        w = np.where(oq[:, :, None] & ~op[:, None, :], 1 / np.where(den == 0, 1, den), 0) + \
            np.where(~oq[:, :, None] & op[:, None, :], -1 / np.where(den == 0, 1, den), 0)
        V3 = L ** 3
        a2 = sum(np.exp(1j * (q @ np.array(e))) * T for e, T in self.TNN.items())
        aq = (a2 + (np.abs(MN) ** 2 * w).sum()) / V3 - self.e2
        Pm = np.zeros(8, complex)
        for it, tau in enumerate(D.TAUS):
            sg = (-1) ** sum(tau)
            Mm = np.conj(Uq[:, it, :])[:, :, None] * sg * Up[:, it, :][:, None, :]   # mass operator at cell (0, tau)
            a2m = sum(np.exp(1j * (q @ np.array(e))) * T for (jt, e), T in self.TNm.items() if jt == it)
            Pm[it] = (a2m + (MN * np.conj(Mm) * w).sum()) / V3
        return aq, Pm

    def grids(self, classes=True):
        """a_hat and P_hat_tau on the full grid. With classes=True, compute cubic-symmetry class representatives for a_hat
        and the symmetric source sum later; P_hat_tau is needed per tau, so it is computed on all q unless classes."""
        L = self.L; ah = np.zeros((L, L, L)); Ph = np.zeros((8, L, L, L), complex)
        for iq in itertools.product(range(L), repeat=3):
            a, P = self.at_q(iq); ah[iq] = np.real(a); Ph[(slice(None),) + iq] = P
        return ah, Ph

    def class_grids(self):
        """a_hat(q) and P_hat_tau(q) on the full grid from cubic-class representatives. Each image g k of a representative k
        follows from cubic symmetry of the uniform sea: a_hat(g k) = a_hat(k), P_hat_{pi tau}(g k) = exp(-i g k . c) P_hat_tau(k),
        with g a signed permutation (g x)_i = s_i x_p(i), pi tau = tau o p, and c_i = (pi tau)_i where s_i = -1 (anchor shift
        of a reflected cell). Checked against grids() at L = 8."""
        L = self.L; ops = [(p, s) for p in itertools.permutations(range(3)) for s in itertools.product((1, -1), repeat=3)]
        ah = np.zeros((L, L, L)); Ph = np.zeros((8, L, L, L), complex); done = np.zeros((L, L, L), bool); nrep = 0
        for iq in itertools.product(range(L), repeat=3):
            key = tuple(sorted(min(x, L - x) for x in iq))
            if done[key]: continue
            a, P = self.at_q(key); nrep += 1
            for p, sg in ops:
                gk = np.array([sg[i] * key[p[i]] for i in range(3)])
                img = tuple(gk % L)
                if done[img]: continue
                ah[img] = np.real(a); qv = 2 * np.pi * gk / L
                for it, tau in enumerate(D.TAUS):
                    t2 = tuple(tau[p[i]] for i in range(3)); c = np.array([t2[i] if sg[i] < 0 else 0 for i in range(3)])
                    Ph[(D.TI[t2],) + img] = np.exp(-1j * qv @ c) * P[it]
                done[img] = True
        assert done.all()
        return ah, Ph, nrep


def gaussian_source(L, sigma):
    """Cell weights w_(R,tau) (sum 8) from a Gaussian of width sigma over cell centroids R + tau/2 about vertex 0.
    sigma = 0: the bare 93 defect (all 8 cells anchored at vertex 0). Returns s_hat_tau(q) = sum_R w e^{-i q R}, shape (8,L,L,L)."""
    w = np.zeros((8, L, L, L))
    if sigma == 0:
        w[:, 0, 0, 0] = 1.0
    else:
        g = np.arange(L); g = np.where(g >= L / 2, g - L, g)
        X, Y, Z = np.meshgrid(g, g, g, indexing='ij')
        for it, tau in enumerate(D.TAUS):
            c = [X + tau[0] / 2, Y + tau[1] / 2, Z + tau[2] / 2]
            c = [np.where(ci > L / 2, ci - L, ci) for ci in c]
            w[it] = np.exp(-(c[0] ** 2 + c[1] ** 2 + c[2] ** 2) / (2 * sigma ** 2))
        w *= 8 / w.sum()
    return np.fft.fftn(w, axes=(1, 2, 3)), w
