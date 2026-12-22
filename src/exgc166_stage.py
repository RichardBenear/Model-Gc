"""EX-GC166 stages. python src/exgc166_stage.py A  (Z, V tables)  |  B  (exact slabs + gates G1-G5)
Outputs results/EX-GC166/exgc166_{A,B}.json. Our construction."""
import os
for k in ('OPENBLAS_NUM_THREADS', 'MKL_NUM_THREADS', 'OMP_NUM_THREADS'):
    os.environ[k] = '1'
import json, sys, time, platform
from pathlib import Path
import numpy as np
sys.path.insert(0, str(Path(__file__).resolve().parent))
import exgc166 as X
import exgc165 as E5

ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT / 'results/EX-GC166'
THZ = np.pi * np.array([1, 7 / 8, 3 / 4, 5 / 8, 1 / 2, 3 / 8, 1 / 4, 1 / 8, 1 / 16, 1 / 32, 1 / 64])
WS = (1.0, 1.5, 2.0, 3.0, 4.0, 6.0)
THIN = np.pi * np.array([1 / 64, 1 / 32, 1 / 16, 1 / 8, 1 / 4, 1 / 2, 3 / 4])
RP = 24.0


def meta():
    return dict(platform=platform.platform(), python=platform.python_version(), numpy=np.__version__,
                t=X.T, set=X.SET_B, weights=[c for c, _ in X.fields()])


def stage_A():
    t0 = time.process_time()
    G = E5.Grid(128, 32)
    out = meta(); out['Z'] = []
    for n in X.NS:
        for th in THZ:
            p0, z, Z = X.Z_of(G, n, th)
            out['Z'].append(dict(n=n, theta=float(th), Pi0=p0, zq=z, Z=Z))
            print('Z', n, round(th / np.pi, 5), p0, Z, flush=True)
    thV = np.linspace(0, np.pi, 257)
    g4 = E5.grid4()
    out['thetaV'] = thV.tolist()
    out['V'] = {str(n): X.V_curve(n, thV, g4).tolist() for n in X.NS}
    out['cpu_s'] = time.process_time() - t0
    return out


def sigma(s, n, w, th_in, Vu):
    th, _ = s.profile(w, th_in, RP)
    Wslab = s.W_profile(n, th)
    return 0.5 * (Wslab - s.Lx * Vu['pi'] - 2 * RP * (Vu[th_in] - Vu['pi'])), Wslab


def uniform(s, n, th):
    return s.W_profile(n, np.full(s.Lx, th)) / s.Lx


def stage_B():
    t0 = time.process_time()
    s = X.Slab(160, 32)
    out = meta(); out.update(Lx=160, Rp=RP, ws=WS, theta_in=THIN.tolist(), rows=[], Vu={})
    for n in X.NS:
        Vu = {'pi': uniform(s, n, np.pi)}
        for th in THIN:
            Vu[th] = uniform(s, n, th)
        out['Vu'][str(n)] = dict(pi=Vu['pi'], **{repr(float(th)): Vu[th] for th in THIN})
        for w in WS:
            for th in THIN:
                sg, Ws = sigma(s, n, w, th, Vu)
                out['rows'].append(dict(n=n, w=w, theta_in=float(th), sigma=sg, Wslab=Ws,
                                        dV=Vu[th] - Vu['pi']))
                print('B', n, w, round(th / np.pi, 5), sg, flush=True)
    # G1: uniform V(pi/2)-V(pi) determinant vs closed form
    g4 = E5.grid4()
    out['G1'] = []
    for n in (4, 8):
        det = uniform(s, n, np.pi / 2) - uniform(s, n, np.pi)
        cf = float(X.V_curve(n, [np.pi / 2], g4)[0])
        out['G1'].append(dict(n=n, det=det, closed=cf, rel=abs(det - cf) / abs(cf)))
    # G2: gentle slab, sigma exact (GE compared in scorer)
    Vu8 = {'pi': uniform(s, 8, np.pi), 0.9 * np.pi: uniform(s, 8, 0.9 * np.pi)}
    out['G2'] = [dict(n=8, w=8.0, theta_in=0.9 * np.pi, sigma=sigma(s, 8, 8.0, 0.9 * np.pi, Vu8)[0],
                      dV=Vu8[0.9 * np.pi] - Vu8['pi'])]
    for n in (4,):
        Vu4 = {'pi': uniform(s, 4, np.pi), 0.9 * np.pi: uniform(s, 4, 0.9 * np.pi)}
        out['G2'].append(dict(n=4, w=8.0, theta_in=0.9 * np.pi, sigma=sigma(s, 4, 8.0, 0.9 * np.pi, Vu4)[0],
                              dV=Vu4[0.9 * np.pi] - Vu4['pi']))
    # G3: blocks 1 and 2
    th, _ = s.profile(2.0, np.pi / 8, RP)
    g3 = []
    for c, M in X.fields():
        m = X.mu(M, X.T, 8, 0, th)
        g3.append(abs(s.g(s.lam(m, 1), exact=True) - s.g(s.lam(m, 2), exact=True)))
    out['G3'] = max(g3)
    # G4, G5 at (n 8, w 2, pi/8)
    ref = next(r['sigma'] for r in out['rows'] if r['n'] == 8 and r['w'] == 2.0 and abs(r['theta_in'] - np.pi / 8) < 1e-12)
    for key, sl in (('G4', X.Slab(224, 32)), ('G5', X.Slab(160, 48))):
        Vu = {'pi': uniform(sl, 8, np.pi), np.pi / 8: uniform(sl, 8, np.pi / 8)}
        alt = sigma(sl, 8, 2.0, np.pi / 8, Vu)[0]
        out[key] = dict(main=ref, alt=alt, rel=abs(alt - ref) / abs(ref))
    out['cpu_s'] = time.process_time() - t0
    return out


if __name__ == '__main__':
    st = sys.argv[1]
    res = stage_A() if st == 'A' else stage_B()
    OUT.mkdir(parents=True, exist_ok=True)
    (OUT / f'exgc166_{st}.json').write_text(json.dumps(res, indent=1))
    print('cpu', res['cpu_s'])
