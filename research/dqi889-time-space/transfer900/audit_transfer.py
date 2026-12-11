"""Find the #663 HMR target in the release-pinned 900Q tape."""
from argparse import ArgumentParser
from collections import Counter
from hashlib import file_digest
from pathlib import Path
import json
import struct

import numpy as np

HEADER = struct.Struct("<16s4I9Q")
PACKET = struct.Struct("<QQ")
F = 261
X = (76,145,271,503,427,106,822,497,829,632,640,666)
Y = (54,151,121,83,243,48,328,232,287,188,97,215)
Z = (223,448,349,320,325,119,590,783,401,416,345,591)
PARENT = "ecc4edfdc6e93298b182f330f333353a0947f9e9313ea9f51340134c7fa23cc0"
CHUNK = 1 << 22


class Tape:
    def __init__(self, path):
        self.path = path
        self.packets = {}
        self.register_q = set()
        with path.open("rb") as f:
            self.h = HEADER.unpack(f.read(HEADER.size))
            assert self.h[0].hex() == "d750c7d5c329d326e3cc9f6834f2b8bf" and self.h[1] == 2
            for _ in range(self.h[4]):
                kind, size = PACKET.unpack(f.read(16))
                assert kind == 0
                row = f.read(size)
                name, length = struct.unpack_from("<II", row)
                targets = np.frombuffer(row[8+name:], dtype="<u4")
                assert len(targets) == length
                self.register_q.update(int(x & np.uint32(0x7fffffff)) for x in targets
                                       if x & np.uint32(0x80000000))
            self.reg_end = f.tell()
            for i in range(1, 12):
                kind, size = PACKET.unpack(f.read(16))
                assert i == kind
                self.packets[i] = (f.tell(), size)
                f.seek(size, 1)
            assert f.tell() == path.stat().st_size
        self.planes = {}
        for i, (pos, size) in self.packets.items():
            if i <= 9 and size:
                self.planes[i] = np.memmap(path, mode="r", offset=pos,
                                           dtype="u1" if i == 1 else "<u4",
                                           shape=(size if i == 1 else size//4,))
        self.ops = self.planes[1]

    def gate_indexes(self, columns):
        left, middle, right = (self.planes[i] for i in (2, 3, 4))
        spots = np.flatnonzero((left == columns[0][0]) & (middle == columns[0][1])
                               & (right == columns[0][2]))
        good = []
        for i in spots:
            if i+len(columns) > len(left):
                continue
            if all(left[i+j] == a and middle[i+j] == b and right[i+j] == t
                   for j, (a,b,t) in enumerate(columns)):
                good.append(int(i))
        return good

    def to_pc(self, indexes):
        target = sorted(set(indexes))
        answer = {}
        used = 0
        for a in range(0, len(self.ops), CHUNK):
            rows = np.flatnonzero(self.ops[a:a+CHUNK] & 0x30 == 0x30)
            while target and target[0] < used+len(rows):
                x = target.pop(0)
                answer[x] = a + int(rows[x-used])
            if not target:
                break
            used += len(rows)
        assert not target
        return answer

    def read(self, a, b):
        seen = np.zeros(5, dtype=np.int64)
        for lo in range(0, a, CHUNK):
            op = self.ops[lo:min(lo+CHUNK,a)]
            seen[:3] += [np.count_nonzero(op & 0x30 == j * 16) for j in (3,2,1)]
            seen[3] += np.count_nonzero(op & 64)
            seen[4] += np.count_nonzero(op & 128)
        cursor = list(map(int, seen))
        for i in range(a,b):
            code = int(self.ops[i])
            n = (code >> 4) & 3
            if n:
                q = tuple(int(self.planes[z][cursor[3-n]]) for z in {1:(7,),2:(5,6),3:(2,3,4)}[n])
                cursor[3-n] += 1
            else:
                q = ()
            bit, cond = None, None
            if code & 64:
                bit = int(self.planes[8][cursor[3]])
                cursor[3] += 1
            if code & 128:
                cond = int(self.planes[9][cursor[4]])
                cursor[4] += 1
            yield (i,code,q,bit,cond)


def changed(op,q):
    return {
        17:q[:1], 18:q[:1], 80:q[:1], 33:q[1:], 34:q,
        49:q[2:], 50:q[1:],
    }.get(op&127, ())


def inspect(tape):
    first=[(F,y,x) for x,y in zip(X,Y,strict=True)]
    second=[(F,x,z) for x,z in zip(X,Z,strict=True)]
    starts, ends = tape.gate_indexes(first),tape.gate_indexes(second)
    positions = tape.to_pc(starts+ends)
    pairs=[]
    for i in starts:
        a=positions[i]
        if not all(tape.ops[a:a+12] == 49):
            continue
        for j in ends:
            b=positions[j]
            if b-a > 500000 or b < a+12 or not all(tape.ops[b:b+12] == 49):
                continue
            scope=0
            flip=[]
            x_touches=[]
            y_writes=[]
            for pc,op,q,bit,cond in tape.read(a+12,b):
                scope += (op==129)-(op==1)
                if F in changed(op,q):
                    flip.append((pc,op,q,scope))
                if set(q)&set(X):
                    x_touches.append((pc,op,q,bit,cond,scope))
                if set(changed(op,q))&set(Y):
                    y_writes.append((pc,op,q,bit,cond,scope))
            end=b+767
            tail=list(tape.read(b,end))
            # Prefix and suffix metadata are used to certify later edits.
            prefix=[row for row in tape.read(max(0,a-2500),a)
                    if set(changed(row[1],row[2])) & (set(X)|{F})]
            pairs.append({"entry":a,"consume":b,"tail":end,"scope_left":scope,
                          "flag_writes":flip,"x_touches":x_touches,
                          "y_write_count":len(y_writes),"y_writes":y_writes[:80],
                          "prefix_x_and_flag_writes":prefix,
                          "tail_ops":dict(Counter(row[1] for row in tail)),
                          "tail_begin":tail[:39],"tail_end":tail[-88:]})
    high={}
    for plane in range(2,8):
        data=tape.planes[plane]
        first=qhist(data,tape.h[2])
        for q in range(889,tape.h[2]):
            high[q]=high.get(q,0)+int(first[q])
    return {"qubits":tape.h[2],"bits":tape.h[3],"ops":tape.h[5],
            "registered_syndrome":len(tape.register_q),"registered_syndrome_max":max(tape.register_q),
            "high_operand_counts":high,"starts":len(starts),"ends":len(ends),"pairs":pairs}


def qhist(data,width):
    h=np.zeros(width,dtype=np.int64)
    for start in range(0,len(data),CHUNK):
        h+=np.bincount(data[start:start+CHUNK],minlength=width)
    return h


def main():
    cli=ArgumentParser(description=__doc__)
    cli.add_argument("parent",type=Path)
    cli.add_argument("output",type=Path)
    args=cli.parse_args()
    with args.parent.open("rb") as f:
        sha=file_digest(f,"sha256").hexdigest()
    assert sha==PARENT,sha
    report=inspect(Tape(args.parent))
    args.output.write_text(json.dumps({"sha256":sha,**report},indent=2)+"\n")
    print({**{k:v for k,v in report.items() if k!="pairs"},
           "pairs":[(j["entry"],j["consume"],j["y_write_count"]) for j in report["pairs"]]},flush=True)
    for j in report["pairs"][:2]:
        print("flag writes:",j["flag_writes"],"X uses:",len(j["x_touches"]),flush=True)
        print("Y writes:",j["y_writes"][:10],flush=True)
        print("last writes before boundary:",j["prefix_x_and_flag_writes"][-30:],flush=True)


if __name__=="__main__":
    main()
