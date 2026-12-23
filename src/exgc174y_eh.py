"""EX-GC174Y: Einstein-Hilbert reference for the two channels.  For a metric depending on x2 only (exgc137b.Metric),
I(eps) = integral over the box of sqrt(g) R (box (Lt, Lt, L, Lt)), R from Christoffels with spectral x2 derivatives.
Pi_EH(n) = d^2 I / d eps^2 (central difference), D_EH = 2 [Pi(2) - Pi(1)].  Ratio conf1 / tt1 is what a single
covariant Einstein-Hilbert term predicts for the ratio of the two vacuum responses.  CVM, our construction."""
import sys, json
from pathlib import Path
ROOT = Path(__file__).resolve().parents[1]; sys.path.insert(0, str(ROOT / 'src'))
import numpy as np
import exgc137b as B


def dz(f, L):
    n = f.shape[0]; q = 2 * np.pi * np.fft.fftfreq(n, d=L / n)
    return np.real(np.fft.ifft(1j * q.reshape((-1,) + (1,) * (f.ndim - 1)) * np.fft.fft(f, axis=0), axis=0))


def I_of(kind, eps, n, L, Lt=2.0, Nz=512):
    met = B.Metric(kind, eps=eps, n=n, L=L, d=4); z = np.arange(Nz) * L / Nz; X = np.zeros((Nz, 4)); X[:, 2] = z
    g = met.g(X); gi = np.linalg.inv(g); dg = np.zeros((Nz, 4, 4, 4)); dg[:, 2] = dz(g, L)       # dg[n, c, a, b] = d_c g_ab
    Gam = 0.5 * (np.einsum('nad,nbdc->nabc', gi, dg) + np.einsum('nad,ncdb->nabc', gi, dg) - np.einsum('nad,ndbc->nabc', gi, dg))
    dGam = np.zeros((Nz, 4, 4, 4, 4)); dGam[:, 2] = dz(Gam, L)                                   # dGam[n, e, a, b, c]
    Ric = (np.einsum('naabd->nbd', dGam) - np.einsum('ndaba->nbd', dGam)
           + np.einsum('naae,nebd->nbd', Gam, Gam) - np.einsum('nade,neba->nbd', Gam, Gam))
    R = np.einsum('nbd,nbd->n', gi, Ric); sg = np.sqrt(np.linalg.det(g))
    return float(np.mean(sg * R) * L * Lt ** 3)


def D_EH(kind, L, h=1e-3):
    Pi = {n: (I_of(kind, h, n, L) + I_of(kind, -h, n, L) - 2 * I_of(kind, 0.0, n, L)) / h ** 2 for n in (1, 2)}
    return 2 * (Pi[2] - Pi[1]), Pi


if __name__ == '__main__':
    out = {}
    for L in (8.0, 16.0):
        t, pt = D_EH('tt1', L); c, pc = D_EH('conf1', L)
        out[str(L)] = dict(tt1=t, conf1=c, ratio_conf_over_tt=c / t, Pi_tt=pt, Pi_conf=pc)
    # sanity: conformal 4D formula, integral sqrt(g) R = 6 int (d sigma)^2 at second order (sigma = eps cos kz)
    for L in (8.0,):
        for n in (1, 2):
            k = 2 * np.pi * n / L; out[f'check_conf_n{n}'] = dict(numeric=out[str(L)]['Pi_conf'][n], formula=6 * k * k * 0.5 * 2 * L * 8.0)
    print(json.dumps(out, indent=1)); (ROOT / 'results/EX-GC174Y').mkdir(exist_ok=True)
    (ROOT / 'results/EX-GC174Y/eh.json').write_text(json.dumps(out, indent=1) + '\n')
