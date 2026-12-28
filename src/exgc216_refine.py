"""Post hoc: extend half-step check to all samples after the energy gate miss."""
import exgc216 as sim
import json

if __name__=="__main__":
    graphs=json.loads((sim.OUT.parent/"EX-GC214/results.json").read_text())
    rows=[sim.run(r,.005) for r in graphs]
    (sim.OUT/"refinement.json").write_text(json.dumps(rows,indent=1)+"\n")
    print("refined max",max(r["energy"] for r in rows))
