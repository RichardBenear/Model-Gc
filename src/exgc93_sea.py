"""EX-GC93 building block: full 3D counted Dirac-Kahler sea (rule G, geometric cell rates) with point mass defects,
exact energy E_ren[N] and its Hellmann-Feynman gradient over the vertex field N(x, y, z).
Same Hamiltonian as exgc90.full3 (checked against it), vectorised. Our construction; not LaViolette's Model G and not Chain Theory."""
import itertools, math
import numpy as np
import exgc90 as D

M0 = 0.2


class Sea:
    def __init__(self, L, m=M0):
        self.L = L; self.m = m; V = L ** 3
        cl = D.cells3(L); self.n = n = len(cl); idx = {c: a for a, c in enumerate(cl)}
        vid = lambda q: (q[0] * L + q[1]) * L + q[2]
        self.anchor = np.array([vid(nv) for nv, t in cl]); self.deg = np.array([sum(t) for _, t in cl])
        verts = [[vid(tuple((nv[a] + s[a]) % L for a in range(3))) for s in itertools.product(*[(0, 1) if t[a] else (0,) for a in range(3)])] for nv, t in cl]
        # cell -> vertex incidence as padded arrays (cells of degree k have 2^k vertices)
        self.cidx = [np.array([c for c, v in enumerate(verts) if len(v) == 2 ** k]) for k in range(4)]
        self.cv = [np.array([verts[c] for c in self.cidx[k]]) for k in range(4)]
        B, A, S, K = [], [], [], []
        for a, (nv, t) in enumerate(cl):
            k = sum(t)
            for i in range(3):
                if t[i]: continue
                tu = list(t); tu[i] = 1; tu = tuple(tu); s = D.sgn(i, t)
                up = tuple(nv); dn = tuple((nv[b] - (1 if b == i else 0)) % L for b in range(3))
                for nu, cf in ((up, -1.0), (dn, 1.0)):
                    B.append(idx[(nu, tu)]); A.append(a); S.append(s * cf); K.append(k)
        self.B, self.A, self.S, self.K = map(np.array, (B, A, S, K))
        self.monos = {k: D.entry_monos(k, 'G') for k in range(3)}
        p = 2 * np.pi * np.arange(L) / L; s2 = 4 * np.sin(p / 2) ** 2
        self.lam = (s2[:, None, None] + s2[None, :, None] + s2[None, None, :]).ravel()

    def rates(self, N):
        lN = np.log(N.ravel()); r = np.empty(self.n)
        for k in range(4):
            r[self.cidx[k]] = np.exp(lN[self.cv[k]].mean(1))
        return r

    def hamiltonian(self, N, defects=()):
        r = self.rates(N); n = self.n; H = np.zeros((n, n)); w = np.zeros(len(self.B))
        for k in range(3):
            s = self.K == k
            for c0, pu, pl in self.monos[k]:
                w[s] += c0 * r[self.B[s]] ** pu * r[self.A[s]] ** pl
        np.add.at(H, (self.B, self.A), self.S * w); H = H + H.T
        mc = np.full(n, self.m)
        for v, dm in defects: mc[self.anchor == v] += dm
        H[np.arange(n), np.arange(n)] += mc * r * (-1.0) ** self.deg
        return H, r, w, mc

    def lno(self, N):
        Nv = N.ravel()[:, None]; om = np.sqrt(Nv ** 4 * self.lam[None, :] + Nv ** 2 * self.m ** 2)
        e = -4 * om.mean(1)
        dom = (4 * Nv ** 3 * self.lam[None, :] + 2 * Nv * self.m ** 2) / (2 * np.where(om > 0, om, 1)) * (om > 0)
        return e, -4 * dom.mean(1)

    def energy(self, N, defects=(), grad=True):
        H, r, w, mc = self.hamiltonian(N, defects); e_l, de_l = self.lno(N)
        if not grad:
            ev = np.linalg.eigvalsh(H); return math.fsum(ev[ev < 0]) - math.fsum(e_l)
        ev, V = np.linalg.eigh(H); Vo = V[:, ev < 0]; E = math.fsum(ev[ev < 0]) - math.fsum(e_l)
        P = Vo @ Vo.T
        Pba = P[self.B, self.A]; dr = np.zeros(self.n)            # dE/dr_c
        for k in range(3):
            s = self.K == k
            for c0, pu, pl in self.monos[k]:
                t = 2 * Pba[s] * self.S[s] * c0 * r[self.B[s]] ** pu * r[self.A[s]] ** pl
                if pu: np.add.at(dr, self.B[s], t * pu / r[self.B[s]])
                if pl: np.add.at(dr, self.A[s], t * pl / r[self.A[s]])
        dr += np.diag(P) * mc * (-1.0) ** self.deg
        g = np.zeros(self.L ** 3); Nf = N.ravel()
        for k in range(4):
            c = self.cidx[k]; vv = self.cv[k]; nk = vv.shape[1]
            np.add.at(g, vv, (dr[c] * r[c] / nk)[:, None] / Nf[vv])
        return E, (g - de_l).reshape(N.shape)
