"""Run python src/exgc218.py from repository root."""
import exgc217 as base
import numpy as np
import json
from concurrent.futures import ProcessPoolExecutor

OUT = base.OUT.with_name("EX-GC218")


def experiment(pair):
    n, seed = pair
    L, i, j, eps, _, shells, meta = base.graph(n, seed)
    vals, vec = base.eigsh(L, k=2, which="SM", tol=1e-11,
                           v0=np.arange(n, dtype=float)+1)
    v = vec[:, 1] * np.sqrt(n)
    if v[np.argmax(abs(v))] < 0:
        v = -v
    assert abs(v.mean()) < 1e-8 and np.max(abs(L@v-meta["gap"]*v)) < 1e-8
    name = f"n{n}_s{seed}.json"
    ref = json.loads((base.OUT/name).read_text())
    assert abs(ref["graph"]["gap"]-vals[1]) < 1e-9
    row = dict(n=n, seed=seed, gap=vals[1], jitter=ref["main"]["late"]["R"]["mean"])

    def energy(a):
        return np.mean(1-np.cos(a*(v[i]-v[j])))

    for key, a in [("A", base.brentq(lambda x: energy(x)-.00082, 0, .6)), ("B", .6)]:
        z = np.exp(1j*a*v)
        args = L, i, j, eps, z, shells, dict(H=energy(a))
        row[key] = dict(rms=a, H=energy(a), main=base.run(args, 8, .02, 200 if seed else 400))
        if not seed:
            row[key]["half"] = base.run(args, 8, .01, 200)
        if key == "B":
            row[key]["linear"] = base.run(args, 0, .02, 200)
    (OUT/name).write_text(json.dumps(row, indent=1)+"\n")
    return name


if __name__ == "__main__":
    OUT.mkdir(exist_ok=True)
    with ProcessPoolExecutor(4) as pool:
        for name in pool.map(experiment, [(n,s) for n in (2048,512,128,32) for s in range(4)]):
            print(name, flush=True)
