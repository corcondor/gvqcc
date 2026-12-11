"""Replay the published transform as a diagnostic on the restored 900Q parent."""
import argparse
import ast
from collections import Counter
from hashlib import sha256
from pathlib import Path
import json
import subprocess
from types import SimpleNamespace

import numpy as np
import zstandard as zstd

from audit_transfer import Tape, HEADER, PACKET, PARENT

REVIEW = "488d756ec782ba5074c08a4d24abee34edb92b9b"
REVIEW_PROGRAM = (
    "research/dqi900-paid-reduction-20261210/source/work/"
    "public-maoxin-chem/measurement_transfer.py"
)
HISTORICAL = "db322b23f47c4f4fd10dbfbd3366166e64df4407da7a1c0d55a7d860e9f265a6"


def as_row(row):
    _, op, qubits, bit, cond = row
    return (op, *qubits, *([0]*(3-len(qubits))), bit or 0, cond or 0)


def published_edits(tape, entry):
    """Use the exact pinned edit function and its dependency checks."""
    raw = subprocess.check_output(["git", "show", f"{REVIEW}:{REVIEW_PROGRAM}"])
    tree = ast.parse(raw.decode("utf-8"))
    declared = {"F", "X", "Y", "Z", "O", "ENTRY", "CONSUME", "END"}
    needed = {"touches", "flag_write", "normalized_edits"}
    allow = []
    for node in tree.body:
        if isinstance(node, ast.Assign) and any(isinstance(t,ast.Name) and t.id in declared
                                                 for t in node.targets):
            allow.append(node)
        if isinstance(node, ast.FunctionDef) and node.name in needed:
            allow.append(node)
    assert len(allow) == len(declared) + len(needed)
    shim = SimpleNamespace(read_rows=lambda obj,a,b,cuts: map(as_row,obj.read(a,b)))
    source = ast.Module(body=allow,type_ignores=[])
    scope = {"phases":shim}
    exec(compile(source, "pinned measurement_transfer.py", "exec"),scope)
    view = SimpleNamespace(geometry=lambda cuts: cuts, read=tape.read, num_bits=tape.h[3])
    return scope["normalized_edits"](view, entry-scope["ENTRY"])


def columns(rows):
    codes = bytearray()
    params = {i:[] for i in range(2,10)}
    for op,a,b,t,m,c in rows:
        codes.append(op)
        arity = (op >> 4) & 3
        if arity == 3:
            params[2].append(a)
            params[3].append(b)
            params[4].append(t)
        elif arity == 2:
            params[5].append(a)
            params[6].append(b)
        elif arity == 1:
            params[7].append(a)
        if op & 64:
            params[8].append(m)
        if op & 128:
            params[9].append(c)
    return {1:bytes(codes), **{i:np.asarray(v,dtype="<u4").tobytes() for i,v in params.items()}}


def prefix_counts(tape, pc):
    out = np.zeros(5,dtype=np.int64)
    for start in range(0,pc,1<<22):
        ops = tape.ops[start:min(start+(1<<22),pc)]
        out += [np.count_nonzero(ops&48==48),np.count_nonzero(ops&48==32),
                np.count_nonzero(ops&48==16),np.count_nonzero(ops&64),
                np.count_nonzero(ops&128)]
    a,b,c,d,e = map(int,out)
    return {1:pc,2:a,3:a,4:a,5:b,6:b,7:c,8:d,9:e}


def pair_candidates(tape, info):
    pairs = info["pairs"]
    if len(pairs)!=1 or tape.h[2]!=900:
        raise ValueError("the released tape must have one confidently bound interval")
    entry = pairs[0]["entry"]
    patch = published_edits(tape,entry)
    start,end = min(patch),max(patch)+1
    before = []
    after = []
    for row in tape.read(start,end):
        gate = as_row(row)
        before.append(gate)
        after.extend(patch.get(row[0],[gate]))
    assert len(before)-len(after)==84
    return start,end,before,after


def write(tape, file, start,end,before,after):
    loc = prefix_counts(tape,start)
    old,new = columns(before),columns(after)
    hdr = list(tape.h)
    hdeltas = [len(new[1])-len(old[1]),*((len(new[i])-len(old[i]))//4 for i in (2,5,7,8,9))]
    for i,v in enumerate(hdeltas,5):
        hdr[i] += v
    h = sha256()

    def emit(put, data):
        h.update(data)
        put(data)

    def port(source,put,offset,size):
        source.seek(offset)
        while size:
            data=source.read(min(4<<20,size))
            if not data:
                raise EOFError("truncated input plane")
            emit(put,data)
            size -= len(data)

    with file.open("wb") as dst, tape.path.open("rb") as src:
        with zstd.ZstdCompressor(level=3,threads=2).stream_writer(dst,closefd=False) as out:
            emit(out.write,HEADER.pack(*hdr))
            port(src,out.write,HEADER.size,tape.reg_end-HEADER.size)
            for i,(offset,size) in tape.packets.items():
                if i>=10:
                    emit(out.write,PACKET.pack(i,size))
                    port(src,out.write,offset,size)
                    continue
                length=size-len(old[i])+len(new[i])
                emit(out.write,PACKET.pack(i,length))
                cut=loc[i]*(1 if i==1 else 4)
                port(src,out.write,offset,cut)
                emit(out.write,new[i])
                port(src,out.write,offset+cut+len(old[i]),size-cut-len(old[i]))
    hist=lambda rows: Counter(row[0] for row in rows)
    first,last=hist(before),hist(after)
    return {"candidate":h.hexdigest(),"expected_historical_candidate":HISTORICAL,
            "historical_sha_exact":h.hexdigest()==HISTORICAL,"window":[start,end],
            "qubits":hdr[2],"instructions":hdr[5],"width_delta":hdr[2]-tape.h[2],
            "instructions_delta":hdr[5]-tape.h[5],
            "ccx_static_delta":last[49]-first[49],
            "static_paid_delta":hdr[6]-tape.h[6]}


def main():
    cli=argparse.ArgumentParser(description=__doc__)
    cli.add_argument("parent",type=Path)
    cli.add_argument("audit",type=Path)
    cli.add_argument("candidate",type=Path)
    args=cli.parse_args()
    info=json.loads(args.audit.read_text())
    assert info["sha256"]==PARENT
    t=Tape(args.parent)
    record=write(t,args.candidate,*pair_candidates(t,info))
    record["parent"]=PARENT
    args.candidate.with_suffix(".json").write_text(json.dumps(record,indent=2)+"\n")
    print(json.dumps(record),flush=True)


if __name__=="__main__":
    main()
