"""Exact observable mask of changing the transient first q23 seed."""
from argparse import ArgumentParser
from hashlib import sha256
from pathlib import Path
import json
import kickmix
import sym
from seed_free import SHA

EMPTY=frozenset()
ENTRANCE=17110
ENDS=(17389,17429)
IGNORE={8,14}

def union(values):
    mask=0
    for v in values:
        for f in v.values():
            mask|=f
    return mask

def candidate(rows):
    s=sym.State()
    s.apply(rows[:ENTRANCE])
    a=s.fork()
    b=s.fork()
    b.q[23]=sym.add(b.q[23],sym.ONE)
    snapshots={}
    last=ENTRANCE
    for cut in (17114,17270,17373,*ENDS):
        a.apply(rows[last:cut],True)
        b.apply(rows[last:cut],True)
        data={q:sym.add(x,y) for q,(x,y) in enumerate(zip(a.q,b.q)) if x!=y}
        debt=sym.add(a.sign,b.sign)
        data_care=union(v for q,v in data.items() if q not in IGNORE)
        phase_care=union([debt])
        row={"cut":cut,"affected_wires":{q:union([v]).bit_count() for q,v in data.items()},
             "data_care_ignoring_q8_q14":data_care.bit_count(),
             "phase_care":phase_care.bit_count(),
             "phase_differences_outside_data_care":(phase_care&~data_care).bit_count(),
             "phase_terms_outside_data_care":{
                str(tuple(sorted(map(str,m)))):(f&~data_care).bit_count()
                for m,f in debt.items() if f&~data_care}}
        if cut==17114: first=union([data[15]])
        if cut==17270:
            def data(q):
                assert a.q[q].keys() <= {EMPTY}
                return a.q[q].get(EMPTY,0)
            factor_a=data(5)^data(11)^data(12)^data(20)
            factor_b=data(11)^data(24)^data(26)
            second=(sym.ALL^factor_a)&factor_b
        if cut in ENDS:
            assert first|second==data_care
            row["union_of_first_and_second_data_masks"]=data_care.bit_count()
        assert a.rot==b.rot
        snapshots[cut]=row
        last=cut
    return {"parent_sha256":SHA,"all_inputs":sym.N,"all_measurement_histories":True,
            "first_carry_care":first.bit_count(),"next_head_care":second.bit_count(),
            "next_head_extra_outside_first":(second&~first).bit_count(),
            "branch_data_masks":snapshots}

def main():
    p=ArgumentParser(description=__doc__)
    p.add_argument("circuit",type=Path)
    p.add_argument("report",type=Path)
    a=p.parse_args()
    assert sha256(a.circuit.read_bytes()).hexdigest()==SHA
    r=candidate(str(kickmix.Circuit.from_file(str(a.circuit))).splitlines()[23:])
    a.report.write_text(json.dumps(r,indent=2)+"\n",encoding="utf-8",newline="\n")
    print({k:v for k,v in r.items() if k!="branch_data_masks"},flush=True)
    for cut in ENDS:print(r["branch_data_masks"][cut],flush=True)

if __name__=="__main__":
    main()
