"""EX-GC176 Part B: ring bosons with twist charge q (plan: spec/EX-GC176_plan.md). Our construction.
  python src/exgc176b.py desk      -> results/EX-GC176/B_desk.json   (B1, B2, FB1-FB3)
  python src/exgc176b.py lattice   -> results/EX-GC176/records/*.json, B_lattice.json  (B3, FB4)
Ring tower as GC172 (t = 0.5): fermions m_j = |sin((2j+1)pi/2n)|, bosons with charge q m_j = |sin((2j+q)pi/2n)|.
K(q) = C [sum_F f(m) - sum_B f(m)], f = m^2 ln m^2, C = 0.0179 (GC172 convention: K < 0 is anti-gravitating).
"""
import json, sys, time
from pathlib import Path
import numpy as np
ROOT = Path(__file__).resolve().parents[1]; OUT = ROOT / 'results/EX-GC176'
C = 0.0179; NS = (4, 6, 8, 12, 16); QS = [k / 8 for k in range(17)]


def fermions(n):
    return np.abs(np.sin((2 * np.arange(n) + 1) * np.pi / (2 * n)))


def bosons(n, q):
    return np.abs(np.sin((2 * np.arange(n) + q) * np.pi / (2 * n)))


def xlnx(m):
    v = np.asarray(m, float) ** 2
    return float(np.sum(np.where(v > 0, v * np.log(np.where(v > 0, v, 1.0)), 0.0)))


def K(n, q):
    return C * (xlnx(fermions(n)) - xlnx(bosons(n, q)))


def desk():
    out = dict(C=C, by_n={})
    fb1 = 0.0; fb2 = True; fb3 = 0.0
    for n in NS:
        d = dict(q=QS, K=[], STr_max_rel=[], harmonic_ratio=[])
        K0 = K(n, 0.0)
        for q in QS:
            f, b = fermions(n), bosons(n, q)
            rel = max(abs(np.sum(f ** (2 * p)) - np.sum(b ** (2 * p))) / np.sum(f ** (2 * p)) for p in range(1, n))
            k = K(n, q); d['K'].append(k); d['STr_max_rel'].append(rel); fb1 = max(fb1, rel)
            odd = abs(q - round(q)) < 1e-12 and int(round(q)) % 2 == 1
            if odd:
                fb2 = fb2 and abs(k) <= 1e-12 * abs(K0)
            else:
                fb2 = fb2 and k < 0
            h = (1 + np.cos(q * np.pi)) / 2
            if h > 1e-12:
                r = (k / K0) / h; d['harmonic_ratio'].append(r)
                if n >= 8: fb3 = max(fb3, abs(r - 1))
            else:
                d['harmonic_ratio'].append(None)
        d['K_q0'] = K0; d['K_q0_GC172_form_minus2.1_over_n2'] = -C * 2.1 / n ** 2
        out['by_n'][n] = d
    out['FB1'] = dict(max_rel=fb1, pass_=bool(fb1 <= 1e-12))
    out['FB2'] = dict(pass_=bool(fb2))
    out['FB3'] = dict(max_dev=fb3, pass_=bool(fb3 <= 0.15))
    OUT.mkdir(parents=True, exist_ok=True)
    (OUT / 'B_desk.json').write_text(json.dumps(out, indent=1) + '\n')
    for n in NS:
        print(n, ' '.join(f"{q:.3f}:{k:+.3e}" for q, k in zip(QS, out['by_n'][n]['K'])))
    print({k: out[k] for k in ('FB1', 'FB2', 'FB3')})


def lattice(stop_h=0.35):
    sys.path.insert(0, str(ROOT / 'src'))
    import exgc172 as G
    n, q, L = 8, 0.5, 24
    rec = OUT / 'records'; rec.mkdir(parents=True, exist_ok=True)
    used = 0.0
    for m in bosons(n, q):
        p = rec / G.name(float(m), L, G.A)
        if p.exists():
            r = json.loads(p.read_text()); used += r['cpu_s']; continue
        if used / 3600 > stop_h:
            print('own stop reached'); break
        t0 = time.time(); r = G.job((float(m), L, G.A)); used += r['cpu_s']
        p.write_text(json.dumps(r, indent=1) + '\n'); print(f"m {m:.6f} done {time.time()-t0:.0f}s, used {used/3600:.3f} core-h", flush=True)
    Dv = lambda r: (r['x']['Pi'] - r['uni']['Pi']) / G.Q ** 2
    old = ROOT / 'results/EX-GC172/records'
    F = [json.loads((old / G.name(float(round(m, 6)), L, G.A)).read_text()) for m in fermions(n)]
    B = [json.loads((rec / G.name(float(m), L, G.A)).read_text()) for m in bosons(n, q)]
    Klat = sum(Dv(r) for r in F) - sum(Dv(r) for r in B)
    fc = K(n, q)
    res = dict(n=n, q=q, L=L, K_lattice=Klat, forecast=fc, ratio=Klat / fc, FB4=bool(0.8 <= Klat / fc <= 1.2),
               boson_cpu_core_h=sum(r['cpu_s'] for r in B) / 3600, meta=B[0]['meta'])
    (OUT / 'B_lattice.json').write_text(json.dumps(res, indent=1) + '\n'); print(res)


if __name__ == '__main__':
    {'desk': desk, 'lattice': lattice}[sys.argv[1]]()
