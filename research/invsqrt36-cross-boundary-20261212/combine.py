"""Port the verified selector branch to the independent early CSA branch."""

import argparse
from pathlib import Path

from common import pinned, tape, prove_window, serialize, write_json, FLEX_KMB, FLEX_SHA, DONOR_SHA


def compose(donor):
    header, parent=pinned()
    _, flex=tape(FLEX_KMB, FLEX_SHA)
    _, other=tape(donor, DONOR_SHA)
    start,stop=19386,19938
    assert other[:start]==flex[:start]
    tail=len(flex)-stop
    assert other[-tail:]==flex[stop:]
    shift=len(parent)-len(flex)
    assert shift==-16
    lo,hi=start+shift,stop+shift
    assert parent[15945:]==flex[15961:]
    replacement=other[start:len(other)-tail]
    proof=prove_window(parent,lo,hi,replacement)
    new_rows=parent[:lo]+replacement+parent[hi:]
    return header,parent,new_rows,dict(donor_window=[start,stop],parent_window=[lo,hi],
                                     parent_range_instructions=hi-lo,
                                     new_range_instructions=len(replacement),proof=proof)


def main():
    cli=argparse.ArgumentParser(description=__doc__)
    cli.add_argument("donor",type=Path)
    cli.add_argument("--out",required=True,type=Path)
    cli.add_argument("--receipt",required=True,type=Path)
    args=cli.parse_args()
    header,original,compiled,evidence=compose(args.donor)
    stats=serialize(header,compiled,original,args.out)
    assert stats["mean_paid"]==1424.9375
    evidence["statistics"]=stats
    evidence["donor_sha256"]=DONOR_SHA
    write_json(args.receipt,evidence)
    print(evidence,flush=True)


if __name__=="__main__":
    main()
