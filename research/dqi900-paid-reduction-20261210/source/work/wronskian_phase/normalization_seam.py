"""Pull the paired physical polynomial code back to the Forney normalization."""

import argparse
from collections import Counter
import json
import mmap
from pathlib import Path

from integrate_polynomial_karatsuba import ANCESTOR_BLOB
from audit_basis import Tape
from phase_projection import read_rows
from polynomial_karatsuba import bits


def columns(rows):
    result = [0]*901
    for j,row in enumerate(rows):
        for bit in bits(row):
            result[bit] ^= 1<<j
    return result


def locus(chart,tape,start,lower,marks):
    sets = {"locator":[int(x,16) for word in chart["locator"]["coefficients"] for x in word],
            "amplitude":[int(x,16) for word in chart["coefficients"] for x in word]}
    live = {name:columns(rows) for name,rows in sets.items()}
    boundaries = sorted({lower,start,*range(lower,start,80000),*marks})
    geometry = tape.geometry(boundaries)
    edges = {}
    hist = {name:Counter() for name in sets}
    affected = {name:[] for name in sets}
    for lo,hi in reversed(list(zip(boundaries,boundaries[1:]))):
        segment = list(read_rows(tape,lo,hi,geometry))
        for j in range(len(segment)-1,-1,-1):
            op,a,b,t,_,_ = segment[j]
            for name,output in live.items():
                if op == 33:
                    output[a] ^= output[b]
                elif op == 34:
                    output[a],output[b] = output[b],output[a]
                elif op == 17:
                    output[900] ^= output[a]
                elif op in (18,80):
                    output[a] = 0
                elif ((op&127)==49 and output[t]) or (
                        (op&127)==33 and output[b] and op&128) or (
                        (op&127)==34 and (output[a] or output[b]) and op&128) or (
                        (op&127) in (17,18,80) and output[a] and op&128) or (
                        (op&127)==50 and (output[b] or output[t])):
                    hist[name][op] += 1
                    affected[name].append((lo+j,op,a,b,t))
        if lo in marks:
            edges[lo] = {n:dict(support=[i for i,v in enumerate(rows[:900]) if v],
                               obstructions=dict(hist[n]),columns=[hex(v) for v in rows])
                         for n,rows in live.items()}
    return dict(start=start,lower=lower,edges=edges,
                obstructions={k:dict(counts=dict(hist[k]),first_from_scan=rows[:15])
                              for k,rows in affected.items()})


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("chart",type=Path)
    p.add_argument("out",type=Path)
    p.add_argument("--decoder",type=Path,default=ANCESTOR_BLOB)
    p.add_argument("--lo",type=int,default=15569018)
    a=p.parse_args()
    chart=json.loads(a.chart.read_text(encoding="utf-8"))
    checkpoints=[15610469,15900000,16149101,16310000,16600000,16900000,17090650,
                 17136791,17754780,17844000,19070000]
    with a.decoder.open("rb") as handle:
        storage=mmap.mmap(handle.fileno(),0,access=mmap.ACCESS_READ)
        tape=Tape(storage,len(storage))
        result=locus(chart,tape,19107119,a.lo,{p for p in checkpoints if p>=a.lo})
    a.out.write_text(json.dumps(result,indent=2)+"\n",encoding="utf-8")
    print(result["obstructions"],flush=True)
    print([(i,{k:(len(v["support"]),v["obstructions"]) for k,v in r.items()})
           for i,r in result["edges"].items()],flush=True)


if __name__=="__main__":
    main()
