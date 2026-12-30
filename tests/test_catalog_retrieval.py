"""Catalog retrieval tests (Codex audit, 2026-12-21): searches that must find known studies.
Run from anywhere: python tests/test_catalog_retrieval.py"""
import subprocess, sys, os
ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
cases = {
    'effective resistance': ['239'],
    'spanning tree': ['239'],
    'least action': ['238'],
    'edge weights': ['238'],
    'probe timing': ['237'],
    'mutual information': ['236'],
    'geometry reconstruction': ['236'],
    'graviton Poisson': ['137','133D','133E','151'],
    'uniform shear': ['137'],
    'shape cost': ['137'],
    'extensive': ['137'],
    'lift rule': ['08','161'],
    'mass generation': ['159-P19','159-P20','159-P21','159-P25','159-P26','160'],
    'origin of mass': ['159-P19','159-P20','159-P25'],
    'relabeling': ['141'],
    'relabelling': ['141'],
    'GC62': ['62'],
    'exchange sign': ['13'],
    'barycentric permutation holonomy': ['174B'],
    'mixed difference ring Wilson': ['174C'],
    'facet rank permutation holonomy': ['174T'],
    'registry heat trace rank crossing': ['174U'],
    'Clifford commutant parity character': ['174V'],
    'support count mismatch face incidence': ['174W'],
    'Friedmann': ['129','132','179'],
    'minisuperspace': ['129','179'],
    'fixed population': ['209'],
    'varying constants': ['209'],
    'holonomy entropy': ['210'],
    'momentum density phase': ['210'],
}
failed = []
for terms, expected in cases.items():
    s = subprocess.check_output([sys.executable, 'tools/build_catalog.py', '--search', *terms.split()],
                                env=dict(os.environ, PYTHONUTF8='1'), encoding='utf-8', cwd=ROOT)
    got = {line.split()[0] for line in s.splitlines() if line.startswith('EX-GC')}
    missing = {'EX-GC'+k for k in expected} - got
    print(terms, 'missing', sorted(missing))
    if missing:
        failed.append(terms)
for query in ("Induced Gravity from a Counted-Vacuum Model", "white paper Codex", "zenodo.24909221"):
    hits = subprocess.check_output([sys.executable, "tools/build_catalog.py", "--search", *query.split()],
                                   env=dict(os.environ, PYTHONUTF8="1"), encoding="utf-8", cwd=ROOT)
    if not any(line.startswith("PUB-CVM-3.4 ") for line in hits.splitlines()):
        failed.append(query)
if failed:
    sys.exit('Failed: ' + str(failed))
