"""Follow up the single archive shift above .01."""
from exgc219 import OUT, prepare, evolve, np, json
from exgc219_scores import spectrum

_,L,e,p,bands,_ = prepare(512,2,False)
ref = json.loads((OUT.parent/"EX-GC218/n512_s2.json").read_text())["B"]["main"]
old = np.array(ref["trace_10"])[:,0]
result = {"GC218":ref["late"]["R"]["mean"]}
for dt in (.02,.01,.005):
    a = evolve(L,e,p[:,2:3],bands,dt)[:,:,0]
    result[str(dt)] = dict(R=a[500:,0].mean(),drift=max(abs(a[:,-2]-a[0,-2])),
                           Rwave=spectrum(a[500:-1,0],.02),Pwave=spectrum(a[500:-1,3],.1),
                           delta10=(a[::50,0]-old).tolist())
print([(k,v["R"],v["Rwave"]["passed"]) for k,v in list(result.items())[1:]])
(OUT/"sensitivity.json").write_text(json.dumps(result,indent=1)+"\n")
