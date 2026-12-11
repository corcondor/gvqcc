#!/usr/bin/env python3
"""Join separate research campaigns by raw circuit SHA; never mix test scopes."""
import csv,json
from pathlib import Path
a=json.load(open("work/aggregate_minimax.json"))
base=Path("newer")
d={}
for item in a["variants"]:
    key=item["kmb_sha256"]
    o={k:item.get(k) for k in ("paid","fine_rotations","synthesized_cost_model")}
    o.update(sha256=key, local_trial=item["name"], record_source="joint_minimax",
             exact_replay=item["full_exact_replay_pass"], external_trial=None)
    for n in (1,64):
        o[f"verified_salts_{n}"]=sum(item.get(f"{salt}_{n}",{}).get("status")=="PASS" for salt in ("default","notebook"))
    d[key]=o
p=list(csv.DictReader(open(base/"circuits.csv")))
for r in p:
    key=r["sha256"]
    row=d.get(key)
    if row is None:
        row=dict(sha256=key,local_trial=None,record_source="mixed_radix_tree",
                 exact_replay=None,paid=int(float(r["paid"])) if r["paid"] else None,
                 fine_rotations=int(float(r["rotations"])) if r["rotations"] else None,
                 synthesized_cost_model=float(r["score"]) if r["score"] else None,
                 verified_salts_1=None,verified_salts_64=0)
        d[key]=row
    row.update(external_trial=r["trial"], tree_csv_status=r["status"],external_radices=r["radices"])
for r in [json.load(open(base/(s+".json"))) for s in ("default","notebook")]:
    assert r["status"]=="PASS" and r["verified_shots"]==200540928
    d[r["circuit_sha256"]]["verified_salts_64"]+=1
fields="sha256 local_trial external_trial external_radices record_source exact_replay tree_csv_status paid fine_rotations synthesized_cost_model verified_salts_1 verified_salts_64".split()
with open("work/combined.csv","w",newline="") as f:
    w=csv.DictWriter(f,fieldnames=fields);w.writeheader();w.writerows(sorted(d.values(),key=lambda r:r["synthesized_cost_model"] if r["synthesized_cost_model"] is not None else 1e90))
print(len(d),len(p),sum(x["status"]=="PASS" for x in p))
