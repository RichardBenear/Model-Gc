"""Summarize all runs, including checks specified in the plan."""
from exgc218 import OUT, json, np

scores = {}
errors = dict(norm=[], energy=[], half=[], extension=[])
for n in (32, 128, 512, 2048):
    rows = [json.loads((OUT/f"n{n}_s{s}.json").read_text()) for s in range(4)]
    scores[n] = {}
    for key, run in (("A","main"), ("B","main"), ("B","linear")):
        data = []
        for row in rows:
            case = row[key]
            result = case[run]
            late = result["late"]
            r = late["R"]["mean"]
            initial = result["trace_10"][0][0]
            high = r >= .95 and late["R"]["minimum"] >= .90
            data.append(dict(initial=initial, R=r, minimum=late["R"]["minimum"],
                             maximum=late["R"]["maximum"], high=int(high),
                             retained=int(r >= initial-.05), jitter=row["jitter"],
                             rms=case["rms"], H=case["H"],
                             **{k:late[k]["mean"] for k in ("phase","edge","local","far")}))
            checks = [result]
            if run == "main" and "half" in case:
                checks.append(case["half"])
                errors["half"].append(abs(case["half"]["late"]["R"]["mean"]-r))
                errors["extension"].append(abs(result["extension"]["R"]["mean"]-r))
            for check in checks:
                for k in ("energy","norm"):
                    errors[k].append(check["all"][k]["maximum"])
        med = {k:float(np.median([d[k] for d in data])) for k in data[0]}
        for k in ("high","retained"):
            med[k] = sum(d[k] for d in data)
        scores[n][key+run] = dict(summary=med, samples=data)
        print(n,key+run, *(round(x,5) for x in med.values()))
scores["errors"] = errors
print({k:max(v) for k,v in errors.items()})
(OUT/"scores.json").write_text(json.dumps(scores,indent=2)+"\n")
