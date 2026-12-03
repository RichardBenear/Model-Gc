"""EX-GC91 post hoc reading (NOT a re-score): compare the measured N-mediated interaction at each source strength
with the kernel prediction built from that strength's actual (nonlinear) Hellmann-Feynman charge.
Reads only results/EX-GC91/EX-GC91_results.json; shares predict() and the box constants with exgc91.py."""
import json, pathlib, numpy as np
L, LT = 32, 32
R = pathlib.Path(__file__).resolve().parent.parent / 'results' / 'EX-GC91'


def predict(qs, qp, Pi):
    lam = np.array([Pi[min(j, L - j)] for j in range(1, L)]); a = np.fft.fft(qs)[1:]; b = np.fft.fft(qp)[1:]
    return float(-np.sum(np.real(np.conj(a) * b) / lam) / (L * LT ** 2))


def main():
    r = json.loads((R / 'EX-GC91_results.json').read_text()); out = {}
    for rule in 'GA':
        Pi = {int(k): v for k, v in r['Pi' + rule].items()}; p = r['prediction'][rule]; rows = r['analysis'][rule]['rows']
        qp = np.array(p['qp']); tab = {}
        for dm, qs in p['qs'].items():
            qs = np.array(qs); tab[dm] = {}
            for d, row in rows.items():
                pr = predict(qs / float(dm), np.roll(qp, int(d)), Pi); me = row['EN_per_dms'][dm]
                tab[dm][d] = dict(meas=me, pred=pr, rel=me / pr - 1)
        out[rule] = dict(Q_per_dm={dm: float(np.sum(qs)) / float(dm) for dm, qs in p['qs'].items()}, table=tab,
                         maxrel={dm: max(abs(v['rel']) for v in t.values()) for dm, t in tab.items()})
        print(rule, 'Q/dm', {k: round(v, 3) for k, v in out[rule]['Q_per_dm'].items()})
        for dm, t in tab.items():
            print(' dm', dm, ' '.join(f"{d}:{v['rel']*100:+.2f}%" for d, v in t.items()))
    (R / 'EX-GC91_posthoc.json').write_text(json.dumps(out, indent=1) + '\n')


if __name__ == '__main__':
    main()
