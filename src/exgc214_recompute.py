"""EX-GC214 independent check: reflected images and weighted curl singular values."""
import os
os.environ["OPENBLAS_NUM_THREADS"] = os.environ["MKL_NUM_THREADS"] = "1"
from pathlib import Path
import json
import numpy as np
from scipy.spatial import Voronoi, ConvexHull

P = Path(__file__).resolve().parents[1]/"results/EX-GC214"


def geometry(r):
    n = r["n"]
    x = np.random.default_rng(r["seed"]).random((n,4))
    cloud = [x]
    for axis in range(4):
        for side in (0,1):
            y = x.copy()
            y[:,axis] = 2*side-y[:,axis]
            cloud.append(y)
    tess = Voronoi(np.vstack(cloud))
    cells = [set(tess.regions[k]) for k in tess.point_region[:n]]
    assert all(-1 not in a for a in cells)
    volume = sum(ConvexHull(tess.vertices[list(a)]).volume for a in cells)
    errors = []
    for key,weight in (("edges","W"),("triangles","V")):
        for face,w in zip(r[key],r[weight]):
            shared = set.intersection(*(cells[i] for i in face))
            coords = tess.vertices[sorted(shared)]
            U,s,_ = np.linalg.svd(coords-coords.mean(axis=0),full_matrices=False)
            d = 5-len(face)
            measure = ConvexHull(U[:,:d]*s[:d]).volume
            a = x[face[1]]-x[face[0]]
            length = np.linalg.norm(a)
            if len(face)==3:
                b = x[face[2]]-x[face[0]]
                length *= np.linalg.norm(b-a*(a@b)/(a@a))/2
            errors.append(abs(measure/length/w-1))
    return dict(volume_error=float(abs(volume-1)),max_relative_weight_error=float(max(errors)),
                checked=len(errors))


def check(r):
    # Build boundary by deleting each simplex vertex in turn.
    ix = {tuple(e):i for i,e in enumerate(r["edges"])}
    A = np.zeros((r["E"],r["F"]))
    for j,t in enumerate(r["triangles"]):
        for k in range(3):
            i = ix[tuple(t[:k]+t[k+1:])]
            A[i,j] = (-1)**k*np.sqrt(r["V"][j]/r["W"][i])
    s = np.linalg.svd(A,compute_uv=False)
    ref = np.array(r["spectrum"])
    observed = np.sort(s[:r["r"]]**2)
    return dict(seed=r["seed"],error=float(max(abs(ref-observed))/ref[-1]),
                zero_tail=float(s[r["r"]]/s[0]) if len(s)>r["r"] else 0.)


if __name__=="__main__":
    rows = json.loads((P/"results.json").read_text())
    g = {r["seed"]:geometry(r) for r in rows[::8]}
    a = [check(r) for r in rows]
    print(g,max(c["error"] for c in a),max(c["zero_tail"] for c in a))
    assert all(max(c["volume_error"],c["max_relative_weight_error"])<1e-7 for c in g.values())
    assert all(max(c["zero_tail"],c["error"])<1e-9 for c in a)
    (P/"recompute.json").write_text(json.dumps(dict(images=g,spectra=a),indent=1)+"\n")
