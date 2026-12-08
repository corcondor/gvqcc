"""Emit the paid-free coordinate reversal in canonical KMB operand-plane order.
All location and amplitude information at runtime is encoded in the syndrome.
"""
from array import array
from hashlib import sha256
import json
from pathlib import Path
import struct
import sys
import zstandard as zstd

ORDER = 4095
PARENTS = {
    'd5ede4446f77330ee5306a26193a44b2dc65662d7234126e2ab2b16a32aceca9',
    '47ccab249282521ff05dff9ca781e8cc4deb909dca51ebb025c78378f62ea96e',
}

def times(a, b):
    s = 0
    while b:
        if b & 1:
            s ^= a
        b >>= 1
        a <<= 1
        if a & 4096:
            a ^= 0x1053
    return s

def frame_planes():
    if sys.byteorder != 'little':
        raise ValueError('little-endian host required')
    op = bytearray()
    left, right, dst, src = [array('I') for _ in range(4)]
    def cx(s, d):
        op.append(194)
        dst.append(d)
        src.append(s)
    for j in range(35):
        for k in range(12):
            op.append(34)
            left.append(12*j + k)
            right.append(12*(69-j) + k)
    for j in range(1,2048):
        for k in range(12):
            a, b = 12*j+k, 12*(ORDER-j)+k
            cx(a, b)
            cx(b, a)
            cx(a, b)
    alpha71 = 1
    for _ in range(71):
        alpha71 = times(alpha71, 2)
    c = 1
    for j in range(1,ORDER):
        c = times(c, alpha71)
        rows = [times(1 << k,c) for k in range(12)]
        gates = []
        def add(s, d):
            rows[d] ^= rows[s]
            gates.append((s,d))
        for k in range(12):
            if not (rows[k] >> k) & 1:
                p = next(i for i in range(k+1,12) if (rows[i] >> k) & 1)
                add(p, k)
            for i in range(12):
                if i != k and ((rows[i] >> k) & 1):
                    add(k, i)
        if rows != [1 << k for k in range(12)]:
            raise ValueError('noninvertible mask transform')
        for s,d in reversed(gates):
            cx(j*12+s, j*12+d)
    return {1:bytes(op),5:left.tobytes(),6:right.tobytes(),
            8:dst.tobytes(),9:src.tobytes()}

def build(source, destination):
    from tempfile import NamedTemporaryFile
    planes = frame_planes()
    oldhash, newhash = sha256(), sha256()
    with zstd.open(source,'rb') as f, NamedTemporaryFile(dir=destination.parent,delete=False) as temp:
        pending = Path(temp.name)
        try:
            def take(n):
                raw = f.read(n)
                if len(raw) != n:
                    raise EOFError('truncated KMB')
                oldhash.update(raw)
                return raw
            with zstd.ZstdCompressor(level=2).stream_writer(temp,closefd=False) as w:
                def emit(raw):
                    w.write(raw)
                    newhash.update(raw)
                h = take(104)
                if struct.unpack_from('<II', h,16) != (2,889):
                    raise ValueError('wrong KMB ABI')
                counts = list(struct.unpack_from('<9Q',h,32))
                for i,k in enumerate((1,2,5,7,8,9)):
                    counts[i] += 2*len(planes.get(k,b''))//(1 if k == 1 else 4)
                emit(h[:32] + struct.pack('<9Q',*counts))
                while True:
                    t,n = struct.unpack('<QQ',take(16))
                    p = planes.get(t,b'')
                    emit(struct.pack('<QQ',t,n+2*len(p)))
                    emit(p)
                    for at in range(0,n,1<<20):
                        emit(take(min(n-at,1<<20)))
                    emit(p)
                    if t == 11:
                        break
                if f.read(1) or oldhash.hexdigest() not in PARENTS:
                    raise ValueError('not a recorded D35 donor')
            temp.flush()
            pending.replace(destination)
        finally:
            pending.unlink(missing_ok=True)
    return {'parent':oldhash.hexdigest(),'sha256':newhash.hexdigest(),
            'qubits':889,'ops':counts[0],'additional_static_paid':0}

if __name__ == '__main__':
    print(json.dumps(build(Path(sys.argv[1]),Path(sys.argv[2])),indent=2))
