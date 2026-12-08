"""Emit the free mask and linear-phase transport for two-anchor projection."""
import argparse
from array import array
from pathlib import Path
import struct
import sys

sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'full889'))
from full_tape import HEADER, MAGIC, PACKET
from measure import TABLES

ORDER = 4095
MASK_BITS = 12*ORDER
EXP = list(map(int,TABLES.antilog[:ORDER]))
LOG = list(map(int,TABLES.log[:ORDER+1]))


def field(a,b):
    return EXP[(LOG[a]+LOG[b])%ORDER] if a and b else 0


def inverse(a):
    if not a: raise ValueError('inverse of zero')
    return EXP[-LOG[a]%ORDER]


def trace(a):
    value = a
    for _ in range(11):
        a = field(a,a)
        value ^= a
    if value not in (0,1): raise ValueError('invalid trace')
    return value


TRACE = [sum(trace(field(x,1<<j))<<j for j in range(12)) for x in range(ORDER+1)]
DUAL = [0]*(ORDER+1)
for _x, _mask in enumerate(TRACE):
    DUAL[_mask] = _x
if len(set(TRACE)) != ORDER+1:
    raise ValueError('trace pairing is singular')


def row_ops(rows):
    out = []
    def update(src,dst):
        rows[dst] ^= rows[src]
        out.append((src,dst))
    for i in range(12):
        pivot = next(j for j in range(i,12) if rows[j] & (1<<i))
        if i != pivot:
            update(i,pivot); update(pivot,i); update(i,pivot)
        for j in range(12):
            if i != j and rows[j] & (1<<i): update(i,j)
    return reversed(out)


def phase_columns(a,b):
    ia,ib,common = inverse(a),inverse(b),inverse(a^b)
    columns = []
    for k in range(24):
        dual = DUAL[1<<(k%12)]
        r = field(dual,ia) if k < 12 else 0
        s = field(dual,ib) if k >= 12 else 0
        c2 = field(r^s,common)
        columns.append((r^field(c2,a),c2))
    return columns


def instructions(a_idx,b_idx):
    cols = phase_columns(EXP[a_idx],EXP[b_idx])
    original = [12*i+j for i in (a_idx,b_idx) for j in range(12)]
    backup = list(range(MASK_BITS,MASK_BITS+24))
    for control,(c1,c2) in zip(original,cols,strict=True):
        for word,c in enumerate((c1,c2)):
            for k in range(12):
                if TRACE[c] & (1<<k): yield (0x90,12*word+k,control)
    for src,dst in zip(original,backup,strict=True):
        yield (0xC2,dst,src)
        yield (0xC2,src,dst)
    a,b = EXP[a_idx],EXP[b_idx]
    for j,x in enumerate(EXP):
        if j in (a_idx,b_idx): continue
        inv = inverse(field(x^a,x^b))
        start = 12*j
        # Adjoint of multiplication by 1/((x+a)(x+b)).
        for src,dst in row_ops([field(1<<i,inv) for i in range(12)]):
            yield (0xC2,start+dst,start+src)
        x2 = field(x,x)
        for control,(c1,c2) in zip(backup,cols,strict=True):
            add = TRACE[field(inv,field(x,c1)^field(x2,c2))]
            for k in range(12):
                if add & (1<<k): yield (0xC2,start+k,control)


def build(a, b, output, restore=False):
    gates = list(instructions(a,b))
    if restore:
        gates.extend(g for g in reversed(gates[:]) if g[0] == 0xC2)
    opcodes = bytes(g[0] for g in gates)
    quantum = array('I',(g[1] for g in gates if g[0] == 0x90))
    bits = array('I',(g[1] for g in gates if g[0] == 0xC2))
    conditions = array('I',(g[2] for g in gates))
    if sys.byteorder != 'little':
        for values in (quantum,bits,conditions): values.byteswap()
    with output.open('wb') as out:
        out.write(HEADER.pack(MAGIC,2,840,MASK_BITS+24,70+ORDER,len(gates),0,0,len(quantum),len(bits),len(conditions),0,0,0))
        for kind,n in (('S',70),('E',ORDER)):
            for i in range(n):
                name = f'{kind}{i}'.encode('ascii')
                addr = (0x80000000 if kind == 'S' else 0) | (12*i)
                block = struct.pack('<II',len(name),12) + name
                block += struct.pack('<12I',*(addr+j for j in range(12)))
                out.write(PACKET.pack(0,len(block))+block)
        for kind,col in enumerate((opcodes,b'',b'',b'',b'',b'',quantum.tobytes(),bits.tobytes(),conditions.tobytes(),b'',bytes(8)),1):
            out.write(PACKET.pack(kind,len(col)))
            out.write(col)


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('output',type=Path)
    p.add_argument('a',type=int)
    p.add_argument('b',type=int)
    p.add_argument('--restore',action='store_true')
    args = p.parse_args()
    if not (0 <= args.a < ORDER and 0 <= args.b < ORDER and args.a != args.b):
        raise ValueError('invalid anchors')
    build(args.a,args.b,args.output,args.restore)


if __name__ == '__main__':
    main()
