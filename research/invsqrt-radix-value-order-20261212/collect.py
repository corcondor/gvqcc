#!/usr/bin/env python3
"""Collect fair-comparison gate counts, exact audit and official verification."""
from pathlib import Path
import hashlib,json,math
import kickmix as km

def read(p):
    try:return json.loads(p.read_text())
    except (FileNotFoundError,ValueError):return None
def sha(p):
    return hashlib.sha256(p.read_bytes()).hexdigest()
def main():
    variants=[]
    for d in sorted(Path("results").iterdir()):
        k=d/"invsqrt.kmb";b=read(d/"build.json");v=read(d/"audit.json")
        if b is None or not k.is_file():continue
        c=km.Circuit.from_file(k)
        t=c.operation_statistics().num_t_like
        r=c.operation_statistics().num_z_pow(4)
        if callable(t):t=t()
        row=dict(name=d.name,kmb_sha256=sha(k),width=c.num_qubits,paid=b["paid"],
                 t=t,fine_rotations=r,num_ops=len(c),full_exact_replay_pass=v is not None)
        for fn in ("parameters.txt","order.json","fit.log","audit.log"):
            p=d/fn
            if p.is_file():
                data=p.read_text().strip()
                if data:row[fn]=json.loads(data) if fn.endswith(".json") else data
        if v is not None:
            m=v["min_margin_turns"];eps=math.pi*m/r
            eq=b["paid"]+t/4+r/4*(.56*math.log2(1/eps)+5.3)
            row.update(min_margin_ticks=v["min_margin_units_2m64"],worst_ratio=v["worst_error_over_tolerance"],
                       verified_inputs=v["inputs"],synthesized_cost_model=c.num_qubits*eq)
        for p in sorted(d.glob("*shot*.json"))+sorted(d.glob("*_1.json")):
            w=read(p)
            if w is not None:row[p.stem]=w
        variants.append(row)
    print(json.dumps(variants,indent=2))
if __name__=="__main__":main()

