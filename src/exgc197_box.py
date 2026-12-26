"""EX-GC197 Addendum: the same forecasts for a periodic box (continuum field on the torus of side B; no fit parameter).
E_box = ln[cosh E(B/2-4) / cosh E(B/2-8)]/4;  J_box from the bubble summed over the box's own momenta."""
import numpy as np
def E_box(m, k, B): E = np.hypot(m, k); return np.log(np.cosh(E * (B / 2 - 4)) / np.cosh(E * (B / 2 - 8))) / 4
def Pi_box(m, j, B, n=1500):
    p = 2 * np.pi * np.arange(-n, n + 1) / B; f = lambda a: 1 / (a[:, None] ** 2 + p[None] ** 2 + m * m); return (f(p) * f(p + 2 * np.pi * j / B)).sum() / B ** 2
def J_box(m, j, B): return 24 * np.pi * m ** 4 * (Pi_box(m, 0, B) - Pi_box(m, j, B)) / (2 * np.pi * j / B) ** 2
if __name__ == '__main__':
    import json; V = json.load(open('results/EX-GC197/EX-GC197_score.json')); B = 30.; k = 2 * np.pi * np.arange(4) / B
    for q, m in enumerate((.2, .4)):
        print('m', m, 'E_net/E_box', np.round(np.array(V['G3']['E'][q]) / E_box(m, k, B), 4), 'J_net/J_box', np.round(np.array(V['G4']['J_net'][q]) / [J_box(m, j, B) for j in (1, 2, 3)], 4), 'J_box', np.round([J_box(m, j, B) for j in (1, 2, 3)], 4))
