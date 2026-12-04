"""Small 4D GC106 comparison with metric variations integrated inside each cell."""

import concurrent.futures
import json
import os
from pathlib import Path
import subprocess
import sys
import types

for variable in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS"):
    os.environ[variable] = "1"

import numpy as np
from numpy.polynomial.legendre import leggauss


REPO = Path(__file__).resolve().parents[1]
OUTPUT = REPO / "results" / "EX-GC106" / "varying_metric_pilot.json"
REVISION = "4cb0644ec0196dc06fc5ff36c6c64fcedffbd8ee"


def load_engine():
    source = REPO / "src"
    sys.path.insert(0, str(source))
    engine = types.ModuleType("pilot_gc106")
    engine.__file__ = str(source / "exgc106.py")
    code = subprocess.check_output(
        ["git", "show", f"{REVISION}:src/exgc106.py"], cwd=REPO
    )
    exec(compile(code, engine.__file__, "exec"), engine.__dict__)
    return engine


def cell_builder(engine, vary_metric, order=6):
    nodes, weights = leggauss(order)
    nodes, weights = (nodes + 1) / 2, weights / 2
    hats = np.stack([1 - nodes, nodes], axis=1)

    def mass_vertex(rule, dimension, momentum, transfer, metric):
        if rule != "W":
            raise ValueError("This pilot integrates the Whitney rule only.")
        orientations = engine.types(dimension, rule)
        indices = np.maximum(orientations, 0)
        bra_phase = np.exp(-1j * (momentum + transfer))
        ket_phase = np.exp(1j * momentum)
        phase_points = nodes if vary_metric else np.full_like(nodes, 0.5)
        wave = weights[:, None] * np.exp(1j * phase_points[:, None] * transfer)
        zeroth = wave.sum(axis=0)
        first = hats.T @ wave
        second = np.einsum("na,nb,nd->abd", hats, hats, wave)
        factors = np.stack(
            [
                np.broadcast_to(zeroth, momentum.shape),
                first[0] + bra_phase * first[1],
                first[0] + ket_phase * first[1],
                second[0, 0] + ket_phase * second[0, 1]
                + bra_phase * second[1, 0] + bra_phase * ket_phase * second[1, 1],
            ],
            axis=1,
        )
        vertex = np.ones((len(momentum), *orientations.shape[:2]), dtype=complex)
        for axis in range(dimension):
            vertex *= factors[:, indices[:, :, axis], axis]
        return vertex * ((orientations[:, :, 0] >= 0) * metric)[None, :, :]

    return mass_vertex


def verify_builder(engine):
    rng = np.random.default_rng(106)
    momentum = rng.uniform(-np.pi, np.pi, size=(13, 4))
    transfer = np.array([0.12, -0.34, 0.56, 0.78])
    metric = rng.normal(size=(16, 16))
    control = cell_builder(engine, False)
    varying6 = cell_builder(engine, True, order=6)
    varying8 = cell_builder(engine, True, order=8)
    zeroth = np.zeros(4)
    comparisons = {
        "constant_cell_vs_gc106": np.max(np.abs(
            control("W", 4, momentum, transfer, metric)
            - engine.Bgen("W", 4, momentum, transfer, metric)
        )),
        "zero_transfer_vs_gc106": np.max(np.abs(
            varying6("W", 4, momentum, zeroth, metric)
            - engine.Bgen("W", 4, momentum, zeroth, metric)
        )),
        "gauss_6_vs_8": np.max(np.abs(
            varying6("W", 4, momentum, transfer, metric)
            - varying8("W", 4, momentum, transfer, metric)
        )),
    }
    if max(comparisons.values()) > 1e-9:
        raise AssertionError(comparisons)
    return comparisons


def run_channel(task):
    direction, polarization, grid, momenta, run_control = task
    engine = load_engine()
    original = engine.Bgen
    varying = cell_builder(engine, True)
    tensor = engine.X.tt_basis(tuple(map(int, direction)), 4)[polarization]
    unit = np.array(list(map(int, direction)), dtype=float)
    unit /= np.linalg.norm(unit)
    mass = 0.5

    def evaluate(vertex, vector):
        engine.Bgen = vertex
        response = engine.respE("W", 4, mass, grid, np.asarray(vector), [tensor])
        return {key: response[key][0][0] for key in ("Pi", "contact", "pair")}

    uniform = evaluate(original, np.zeros(4))
    results = []
    for q in momenta:
        for label, vertex in (
            [("constant", original), ("varying", varying)]
            if run_control else [("varying", varying)]
        ):
            temporal = evaluate(vertex, [0, 0, 0, q])
            spatial = evaluate(vertex, [*(q * unit), 0])
            secants = {
                name: {part: (raw[part] - uniform[part]) / q**2 for part in uniform}
                for name, raw in (("temporal", temporal), ("spatial", spatial))
            }
            item = {
                "direction": direction,
                "polarization": polarization,
                "internal_grid": grid,
                "q": q,
                "mass": mass,
                "rule": label,
                "uniform": uniform,
                "raw_temporal": temporal,
                "raw_spatial": spatial,
                **secants,
                "speed_proxy": float(np.sqrt(secants["spatial"]["Pi"] / secants["temporal"]["Pi"])),
            }
            print(json.dumps(item), flush=True)
            results.append(item)
    return results


def main():
    checks = verify_builder(load_engine())
    print("Validation", checks, flush=True)
    tasks = [
        ("111", "x", 12, (0.02, 0.04), True),
        ("111", "p", 12, (0.02, 0.04), False),
        ("100", "p", 12, (0.02,), False),
        ("100", "x", 12, (0.02,), False),
        ("111", "x", 16, (0.02,), False),
    ]
    with concurrent.futures.ProcessPoolExecutor(max_workers=3) as pool:
        rows = [row for channel in pool.map(run_channel, tasks) for row in channel]
    output = {"revision": REVISION, "validation": checks, "rows": rows}
    OUTPUT.write_text(
        json.dumps(output, indent=2) + "\n", encoding="utf-8"
    )


if __name__ == "__main__":
    main()
