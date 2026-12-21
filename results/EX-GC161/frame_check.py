"""EX-GC161. One GC08 frame with six fixed identity neighbours. Python 3 + NumPy."""
import itertools
import json
import numpy as np


def short_lift(r):
    """Positive scalar quaternion for a rotation strictly below pi."""
    w = np.sqrt(1 + np.trace(r)) / 2
    return np.r_[w, [(r[i, j] - r[j, i]) / (4 * w)
                     for i, j in [(2, 1), (0, 2), (1, 0)]]]


def calculate():
    eye = np.eye(3, dtype=int)
    group = [eye[list(p)] * signs for p in itertools.permutations(range(3))
             for signs in itertools.product([-1, 1], repeat=3)
             if np.linalg.det(eye[list(p)] * signs) > 0]
    states = sorted((r for r in group if np.trace(r) >= 0),
                    key=lambda r: -np.trace(r))
    assert len(group) == 24 and len(states) == 15
    assert np.array_equal(states[0], eye)
    q = np.array([short_lift(r) for r in states])
    # Scalar part of inverse(q_i) q_j must be strictly positive.
    a = (q @ q.T > 1e-8).astype(int) - np.eye(len(states), dtype=int)
    assert np.array_equal(a, a.T)
    assert sorted(a.sum(axis=1)) == [7]*8 + [9]*6 + [14]
    levels = []
    for ratio in (0., 0.01, 0.1):
        h = np.diag([0] + [6]*(len(states)-1)) - ratio*a
        e = np.linalg.eigvalsh(h)
        assert np.isclose(e.sum(), 84)
        assert np.isclose(e @ e, 14*36 + 124*ratio**2)
        gaps, counts = np.unique(np.round(e[1:]-e[0], 7), return_counts=True)
        levels.append(dict(t_over_J=ratio, ground_over_J=round(float(e[0]), 10),
                           gaps_over_J=gaps.tolist(), multiplicities=counts.tolist()))
    return dict(cube_rotations=len(group), allowed_states=len(states),
                undirected_edges=int(a.sum()//2), spectra=levels)


if __name__ == "__main__":
    print(json.dumps(calculate(), indent=2))
