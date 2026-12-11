#!/usr/bin/env python3
"""Join physical tapes, full-error census and numerical minimax sweep."""
import csv,json
from pathlib import Path
out=Path("work")
data=json.loads((out/"summary2.json").read_text())
census={x["sha256"]:x for x in json.loads((out/"census.json").read_text())}
trim=json.loads((out/"sweep_trim.json").read_text())
for x in data:
    hit=census.get(x["kmb_sha256"])
    if hit:x["error_census"]=hit
    d=Path("results")/x["name"]
    p=d/"extra.txt"
    if p.exists():x["experiment_extra"]=p.read_text().strip()
    fl=d/"fit.log"
    if fl.exists():
        x["minimax_model"]=[s for s in fl.read_text().splitlines() if s.startswith("exact modeled min_margin_ticks")][:1]
fields=["name","width","paid","fine_rotations","min_margin_ticks","worst_ratio","failures",
        "synthesized_cost_model","official_1_salts_passed","official_64_salts_passed","kmb_sha256"]
with (out/"aggregate_minimax.csv").open("w",newline="") as f:
    writer=csv.DictWriter(f,fieldnames=fields);writer.writeheader()
    for x in sorted(data,key=lambda x:x.get("synthesized_cost_model",float("inf"))):
        vals={k:x.get(k) for k in fields}
        vals["failures"]=x.get("error_census",{}).get("violations",0 if x["full_exact_replay_pass"] else None)
        for n in (1,64):
            vals[f"official_{n}_salts_passed"]=sum(
                x.get(s+"_"+str(n),{}).get("status")=="PASS" for s in ("default","notebook")
            )
        writer.writerow(vals)
(out/"aggregate_minimax.json").write_text(json.dumps(dict(
    emitted_entries=len(data),unique_physical_kmbs=len({x["kmb_sha256"] for x in data}),
    exact_full_replay_pass_entries=sum(x["full_exact_replay_pass"] for x in data),
    census_entries=len(census),modeled_trimming_candidates=len(trim),variants=data,trim_screen=trim
),indent=2)+"\n")
