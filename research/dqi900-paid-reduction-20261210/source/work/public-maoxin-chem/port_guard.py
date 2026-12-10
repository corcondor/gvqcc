"""Match the public guarded uncomputation to the pinned 900Q decoder body."""
import argparse
import hashlib
import json
import mmap
from pathlib import Path
import sys


HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "fda-paid"))
from phase_projection import Tape, read_rows


def normalized(rows):
    """Canonicalize physical quantum and classical wire names independently."""
    qmap, bmap = {}, {}
    out = []
    for code, qubits, measurement, condition in rows:
        q = [qmap.setdefault(wire, len(qmap)) for wire in qubits]
        m = bmap.setdefault(measurement, len(bmap)) if measurement is not None else None
        c = bmap.setdefault(condition, len(bmap)) if condition is not None else None
        out.append([code, q, m, c])
    return out, tuple(qmap), tuple(bmap)


def target_windows(tape, sites):
    for site in sites:
        opcode = bytes(row[0] for row in site["parent"]["gates"])
        for tag, start, size in tape.sections:
            if tag == 1:
                break
        found = []
        offset = start
        while (offset := tape.source.find(opcode, offset, start+size)) >= 0:
            found.append(offset-start)
            offset += 1
        yield site, found


def candidates(tape, sites):
    matches = list(target_windows(tape, sites))
    cuts = {0}
    for site, starts in matches:
        width = len(site["parent"]["gates"])
        for start in starts:
            cuts.update((start,start+width))
    geometry = tape.geometry(cuts)
    for site, starts in matches:
        original = site["parent"]["gates"]
        ref, q1, b1 = normalized(original)
        count = 0
        shapes = []
        for start in starts:
            stop = start + len(original)
            decoded = []
            for raw,a,b,t,m,c in read_rows(tape,start,stop,geometry):
                q = (a,b,t)[:raw >> 4 & 3]
                decoded.append([raw,list(q),m if raw & 64 else None,c if raw & 128 else None])
            rendered, q2, b2 = normalized(decoded)
            if rendered != ref:
                shapes.append(sum(a != b for a,b in zip(ref,rendered,strict=True)))
                continue
            count += 1
            yield site, start, dict(zip(q1,q2,strict=True)), dict(zip(b1,b2,strict=True))
        print(site["parent"]["begin"],len(original),"opcode",len(starts),"canonical",count,
              "mismatching gates",shapes[:8], flush=True)


def main(path):
    source_pin = "a7aa01c6ec22b118ea73612180eb0bfb271d39fe9e0463e8f64d13738e66c571"
    sites = json.loads((HERE / "guard-sites.json").read_text(encoding="utf-8"))
    with path.open("rb") as file:
        if hashlib.file_digest(file, "sha256").hexdigest() != source_pin:
            raise ValueError("the decoder body does not match the pinned SHA-256")
        data = mmap.mmap(file.fileno(),0,access=mmap.ACCESS_READ)
        tape = Tape(data,len(data))
        mapped = []
        for site, where, qm, bm in candidates(tape,sites):
            mapped.append(dict(old_begin=site["parent"]["begin"],body_begin=where,q=qm,b=bm))
        (HERE / "guard-matching.json").write_text(json.dumps(mapped,indent=2)+"\n",encoding="utf-8")
        print("all mapped",len(mapped),flush=True)


if __name__ == "__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("body", type=Path)
    main(parser.parse_args().body)
