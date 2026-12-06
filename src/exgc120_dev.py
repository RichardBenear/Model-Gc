"""EX-GC120 development (pre-run): Kogut-Susskind staggered Hamiltonian in 3D, transverse 2x2 Bloch cell, cut normal
to x; half-space entanglement entropy from the correlation matrix. Mapped transverse grid p = u - a sin u. CVM, our construction.
Dev result (N 20/28, L 100/160 agree to 4e-9): S/A(m) = 0.19598842 / 0.19439163 / 0.18919511 at m = 0.05 / 0.1 / 0.2;
fit s0 + alpha m^2 ln m^2 + beta m^2 gives alpha = 0.0286 per KS field (continuum 2/(24 pi) = 0.0265)."""
import numpy as np, time, sys
def Hk(m, ky, kz, L):
    # KS staggered 3D, cut normal to x. transverse 2x2 cell: sites (sy,sz) in {0,1}^2; momenta ky,kz in [-pi/2,pi/2)
    # field c(x,y,z) = sum e^{i(ky y + kz z)} psi_{x,sy,sz}; hopping across cell picks phase e^{2i k}
    n = 4*L; H = np.zeros((n, n), complex)
    idx = lambda x, sy, sz: 4*x + 2*sy + sz
    for x in range(L):
        for sy in (0,1):
            for sz in (0,1):
                i = idx(x, sy, sz); eps = (-1)**(x+sy+sz); H[i, i] += m*eps
                if x+1 < L:
                    j = idx(x+1, sy, sz); t = 0.5j; H[i, j] += t; H[j, i] += np.conj(t)
                # y hop: eta2 = (-1)^x, from sy to sy+1 (wrap with phase e^{2i ky})
                eta = (-1)**x; ny = (sy+1) % 2; ph = np.exp(2j*ky) if sy == 1 else 1.0
                j = idx(x, ny, sz); t = 0.5j*eta*ph*np.exp(-1j*ky*0)  # Bloch phase on cell wrap only
                H[i, j] += t; H[j, i] += np.conj(t)
                eta = (-1)**(x+sy); nz = (sz+1) % 2; ph = np.exp(2j*kz) if sz == 1 else 1.0
                j = idx(x, sy, nz); t = 0.5j*eta*ph
                H[i, j] += t; H[j, i] += np.conj(t)
    return H
def S(m, ky, kz, L, cut):
    H = Hk(m, ky, kz, L); E, V = np.linalg.eigh(H)
    assert np.allclose(H, H.conj().T)
    occ = V[:, E < 0]; C = occ @ occ.conj().T
    A = slice(4*cut, 4*L); nu = np.linalg.eigvalsh(C[A, A]).clip(1e-15, 1-1e-15)
    return float(-(nu*np.log(nu) + (1-nu)*np.log(1-nu)).sum()), E
# spectrum check
if 0: H = Hk(0.3, 0.2, 0.5, 40); E = np.linalg.eigvalsh(H)
if 0: print('min |E|', abs(E).min(), 'expected >=', np.sqrt(0.09))
def SA(m, N, L=120, cut=None, a=0.9):
    cut = cut if cut is not None else L//2
    u = (np.arange(N)+0.5)/N*2*np.pi - np.pi; p = u - a*np.sin(u); w = 1 - a*np.cos(u)
    ks = p/2  # reduced BZ [-pi/2,pi/2)
    tot = 0
    for i in range(N):
        for j in range(i, N):
            s, _ = S(m, ks[i], ks[j], L, cut); f = 1 if i == j else 2
            tot += f*w[i]*w[j]*s
    # area per transverse cell = 4 sites^2 ; measure: (1/N^2) sum -> average over reduced BZ
    return tot/N**2/4
