"""Merge the A/B passes of showcase_ab.sh: OUT/<side>-r<k>/<scenario>.json (one repetition each) ->
OUT/<side>/<scenario>.json with the three repetitions as the campaign writes them (rep 0..2, the
first pass's header, conditions.reps = 3, started / finished spanning the passes)."""
import json
import sys
from pathlib import Path

out = Path(sys.argv[1])
for side in "AB":
    passes = sorted(out.glob(f"{side}-r[0-9]"))
    dest = out / side
    dest.mkdir(exist_ok=True)
    names = sorted({p.name for d in passes for p in d.glob("*.json")})
    for name in names:
        docs = [json.loads((d / name).read_text()) for d in passes]
        doc = docs[0]
        runs = []
        for k, d in enumerate(docs):
            for r in d["runs"]:
                runs.append({**r, "rep": k})
        doc["runs"] = runs
        doc["conditions"]["reps"] = len(docs)
        doc["started"] = min(d["started"] for d in docs)
        doc["finished"] = max(d["finished"] for d in docs)
        (dest / name).write_text(json.dumps(doc, indent=1, ensure_ascii=False) + "\n")
    print(side, len(passes), "passes,", len(names), "scenarios")
