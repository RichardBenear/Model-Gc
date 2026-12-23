"""EX-GC175 separate recomputation path (real space, dense matrices).

Builds the naive Dirac operator in position space (antiperiodic, explicit gammas), inverts it, forms the full
(sigma, pi) fluctuation Hessian H_xy = delta_xy/g + tr[S_xy G_a S_yx G_b] including the sigma-pi cross block,
and takes (1/2V) ln det' H (one Goldstone zero mode dropped). Shares only the definitions (lattice, coupling,
strain) with src/exgc175.py: no FFT, no momentum-space formulas, gap solved by bisection on the real-space trace.

Run: python src/exgc175_recompute.py   (writes results/EX-GC175/recompute.json)
"""
import itertools
import json
import sys

import numpy as np

sys.path.insert(0, "src")
import exgc175 as main_path  # noqa: E402  (only for the FFT values compared against)

ND = 4
s1 = np.array([[0, 1], [1, 0]], complex)
s2 = np.array([[0, -1j], [1j, 0]], complex)
s3 = np.array([[1, 0], [0, -1]], complex)
I2 = np.eye(2)
# Euclidean hermitian gammas {g_mu, g_nu} = 2 delta
G = [np.kron(s1, s) for s in (s1, s2, s3)] + [np.kron(s2, I2)]
G5 = G[0] @ G[1] @ G[2] @ G[3]


def dirac(L, t, s):
    sites = list(itertools.product(range(L), repeat=ND))
    idx = {x: i for i, x in enumerate(sites)}
    V = len(sites)
    D = np.zeros((4 * V, 4 * V), complex)
    for x in sites:
        i = idx[x]
        D[4 * i:4 * i + 4, 4 * i:4 * i + 4] += s * np.eye(4)
        for mu in range(ND):
            for sgn in (+1, -1):
                y = list(x)
                y[mu] += sgn
                phase = 1.0
                if y[mu] == L:
                    y[mu] = 0
                    phase = -1.0
                if y[mu] == -1:
                    y[mu] = L - 1
                    phase = -1.0
                j = idx[tuple(y)]
                D[4 * i:4 * i + 4, 4 * j:4 * j + 4] += 0.5 * sgn * phase * t[mu] * G[mu]
    return D, V


def gap_sigma(L, t, g):
    def f(s):
        D, V = dirac(L, t, s)
        S = np.linalg.inv(D)
        return np.real(np.trace(S)) / V / s - 1.0 / g   # tr S / V = 4 s <1/(E^2+s^2)>
    lo, hi = 1e-6, 20.0
    for _ in range(60):
        mid = 0.5 * (lo + hi)
        if f(mid) > 0:
            lo = mid
        else:
            hi = mid
    return 0.5 * (lo + hi)


def f_rpa_real(L, t, g):
    s = gap_sigma(L, t, g)
    D, V = dirac(L, t, s)
    S = np.linalg.inv(D).reshape(V, 4, V, 4)
    verts = [np.eye(4), 1j * G5]
    H = np.zeros((2 * V, 2 * V))
    for a in range(2):
        for b in range(2):
            # tr[S_xy Va S_yx Vb]
            A = np.einsum("xiyj,jk->xiyk", S, verts[b])
            B = np.einsum("yjxk,ki->yjxi", S, verts[a])
            M = np.einsum("xiyj,yjxi->xy", A, B)
            H[a * V:(a + 1) * V, b * V:(b + 1) * V] = np.real(M)
    H += np.eye(2 * V) / g
    H = 0.5 * (H + H.T)
    ev = np.sort(np.abs(np.linalg.eigvalsh(H)))
    return s, 0.5 * np.log(ev[1:]).sum() / V, ev[0], ev[1]


def fft_values(L, t, g):
    K = main_path.grid(L)
    a = main_path.amps(K, t)
    s = main_path.solve_gap(main_path.E2(a), g)
    return s, main_path.f_rpa(a, s, g)[0]


def main():
    out = []
    for L in (4,):
        K = main_path.grid(L)
        gc = 1.0 / (4 * np.mean(1.0 / main_path.E2(main_path.amps(K, [1.0] * 4))))
        for ratio in (1.2, 2.0):
            g = ratio * gc
            row = {"L": L, "g_over_gc": ratio}
            vals = {}
            for eps in (0.0, 0.02):
                t = [np.exp(eps), np.exp(-eps), 1.0, 1.0]
                sr, fr, z0, z1 = f_rpa_real(L, t, g)
                sf, ff = fft_values(L, t, g)
                vals[eps] = (fr, ff)
                row[f"eps{eps}"] = {"sigma_real": sr, "sigma_fft": sf, "F_rpa_real": fr, "F_rpa_fft": ff,
                                    "zero_mode": z0, "next_mode": z1}
                print(f"L={L} g/gc={ratio} eps={eps}: sigma {sr:.10f}/{sf:.10f} "
                      f"F_rpa real {fr:.12f} fft {ff:.12f} zero {z0:.1e} next {z1:.3e}", flush=True)
            dr = vals[0.02][0] - vals[0.0][0]
            df = vals[0.02][1] - vals[0.0][1]
            row["dF_real"], row["dF_fft"] = dr, df
            row["dF_rel_diff"] = abs(dr - df) / abs(df)
            print(f"  strain difference real {dr:.6e} fft {df:.6e} rel {row['dF_rel_diff']:.1e}")
            out.append(row)
    with open("results/EX-GC175/recompute.json", "w") as fh:
        json.dump(out, fh, indent=1)


if __name__ == "__main__":
    main()
