"""Portable PR697 ANGLE helpers for the single-bit HMR circuit family.

All Boolean functions are packed by address. KMB here is the restricted
KickMix v2 format used by these banks. Unsupported operations are rejected.
No V9 directory, blank file, or native extension is needed for this module.
"""
from collections import Counter
from dataclasses import dataclass
from pathlib import Path
from struct import Struct, pack, unpack
from typing import NamedTuple

if __package__:
    from . import inner
else:
    import inner

N, M, addresses, word = inner.N, inner.M, inner.addresses, inner.word
bits, lin, reduce = inner.ids, inner.apply, inner.red


def one(x):
    """Least set bit index, or -1 for zero."""
    return (x & -x).bit_length() - 1


def transpose(columns, n):
    rows = [0] * n
    for j, mask in enumerate(columns):
        for i in bits(mask):
            rows[i] |= 1 << j
    return rows


def span(columns):
    """Echelon dictionary and relations in the original column coordinates."""
    basis, kernel = {}, []
    for i, value in enumerate(columns):
        residual, mask = inner.add(basis, value, 1 << i)
        if residual == 0:
            kernel.append(mask)
    return basis, kernel


def redx(basis, x):
    residual, mask = reduce(basis, x)
    if residual:
        raise AssertionError("requested wire is outside the live span")
    return mask


def preparekill(U, n):
    """Complete a stable n-wire prefix with triangular quadratic relations.

    Return coordinate masks Y and pair lists P. For V[i] = lin(U, Y[i]),
    V[n+s] equals XOR(V[i] & V[j] for i,j in P[s]), with i,j < n+s.
    This allows a reverse HMR sweep, using only wires still present.

    Eliminating products against U alone would miss sums of products that
    land in span(U). Retain independent residuals in a quotient basis.
    Its low label bits address U and the high bits address residual pairs.
    """
    size = len(U)
    if not 0 <= n <= size:
        raise ValueError("invalid number of stable wires")
    rows = [1 << j for j in range(n)]
    recipes = []
    if n == size:
        return rows, recipes

    basis, kernel = span(U)
    chosen = inner.bs(rows)
    values = list(U[:n])
    pairs = []
    low = (1 << size) - 1

    def extend(mask, recipe):
        if inner.add(chosen, mask)[0]:
            rows.append(mask)
            values.append(lin(U, mask))
            recipes.append(recipe)

    # Dependent columns can be made identically zero by a change of basis.
    for mask in kernel:
        extend(mask, [])

    i = 1
    while len(rows) < size:
        if i >= len(values):
            raise AssertionError(f"quadratic closure stopped at {len(rows)}/{size}, kept {n}")
        for j in range(i):
            product = values[i] & values[j]
            residual, label = inner.add(basis, product, 1 << (size + len(pairs)))
            if residual:
                pairs.append((i, j))
                continue
            # The newest high bit represents the current product, which
            # did not add a pivot and need not be retained in pairs.
            mask = label & low
            if not reduce(chosen, mask)[0]:
                continue
            previous = (label >> size) ^ (1 << len(pairs))
            extend(mask, [pairs[t] for t in bits(previous)] + [(i, j)])
            if len(rows) == size:
                break
        i += 1
    return rows, recipes


class Op(NamedTuple):
    raw: int
    wires: tuple
    measurement: int | None = None
    condition: int | None = None


def cx(a, b):
    if b is None or a == b:
        raise ValueError("invalid CX target")
    return Op(17, (b,)) if a is None else Op(33, (a, b))


def cz(a, b):
    """Phase correction on b0. None denotes the constant one."""
    if a is None and b is None:
        return Op(128, (), None, 0)
    if a is None or b is None or a == b:
        return Op(144, (b if a is None else a,), None, 0)
    return Op(160, (a, b), None, 0)


_MAGIC = bytes.fromhex("d750c7d5c329d326e3cc9f6834f2b8bf")
_HEADER = Struct("<4I9Q")
_CHUNK = Struct("<QQ")
_ARITY = {17: 1, 33: 2, 49: 3, 80: 1, 128: 0, 144: 1, 160: 2}
# Separate qubit columns per arity. Section 1 holds the instruction tags,
# 8 and 9 are classical destinations and conditions, both fixed to b0.
_WIRE_SECTIONS = ((), (7,), (5, 6), (2, 3, 4))


def _chunk(tag, payload):
    return _CHUNK.pack(tag, len(payload)) + payload


def _register(name, start, size):
    ids = [0x80000000 + start + j for j in range(size)]
    return _chunk(0, pack("<II", len(name), size) + name + pack(f"<{size}I", *ids))


_REGISTERS = _register(b"selection", 0, 11) + b"".join(
    _register(f"word_{i}".encode(), 11 + 7*i, 7) for i in range(5)
)


def _counts(tags):
    c = Counter(tags)
    if c.keys() - _ARITY.keys():
        raise ValueError("unsupported ANGLE opcode")
    return (len(tags), c[49], c[33] + c[160], c[17] + c[80] + c[144],
            c[80], c[128] + c[144] + c[160], 0, 0, 0)


def _width(header):
    if header[0] != 2 or header[2:4] != (1, 6) or not 46 <= header[1] <= 128:
        raise ValueError("expected a v2 ANGLE circuit with one bit and 46..128 qubits")
    return header[1]


def _validate(op, width):
    if len(op.wires) != _ARITY.get(op.raw):
        raise ValueError(f"unsupported ANGLE operation {op!r}")
    if (op.measurement != (0 if op.raw == 80 else None)
            or op.condition != (0 if op.raw >= 128 else None)):
        raise ValueError("expected only HMR to b0 and phase corrections on b0")
    if len(set(op.wires)) != len(op.wires) or any(q < 0 or q >= width for q in op.wires):
        raise ValueError(f"invalid operands {op.wires} for width {width}")


@dataclass
class NativeKMB:
    header: tuple
    ops: list

    @classmethod
    def blank(cls, width=128):
        obj = cls((2, width, 1, 6) + (0,) * 9, [])
        _width(obj.header)
        return obj

    @classmethod
    def read(cls, path):
        return cls.parse(Path(path).read_bytes())

    @classmethod
    def parse(cls, raw):
        pos = len(_MAGIC)
        if not raw.startswith(_MAGIC) or len(raw) < pos + _HEADER.size:
            raise ValueError("invalid KMB prefix")
        header = _HEADER.unpack_from(raw, pos)
        width = _width(header)
        pos += _HEADER.size
        if not raw.startswith(_REGISTERS, pos):
            raise ValueError("unexpected ANGLE registers")
        pos += len(_REGISTERS)

        def section(tag, size):
            nonlocal pos
            if (pos + _CHUNK.size + size > len(raw)
                    or _CHUNK.unpack_from(raw, pos) != (tag, size)):
                raise ValueError(f"malformed KMB section {tag}")
            pos += _CHUNK.size + size
            return raw[pos-size:pos]

        tags = section(1, header[4])
        if _counts(tags) != header[4:]:
            raise ValueError("incorrect KMB instruction totals")
        columns = {}
        for index, length in enumerate((header[5],)*3 + (header[6],)*2 + (header[7],), 2):
            columns[index] = iter(unpack(f"<{length}I", section(index, 4*length)))
        for tag, length in ((8, 4*header[8]), (9, 4*header[9]), (10, 0), (11, 8)):
            if any(section(tag, length)):
                raise ValueError(f"unsupported nonzero contents in KMB section {tag}")
        if pos != len(raw):
            raise ValueError("trailing data after KMB sections")
        ops = []
        for tag in tags:
            wires = tuple(next(columns[i]) for i in _WIRE_SECTIONS[_ARITY[tag]])
            op = Op(tag, wires, 0 if tag == 80 else None, 0 if tag >= 128 else None)
            _validate(op, width)
            ops.append(op)
        return cls(header, ops)

    def to_bytes(self):
        width = _width(self.header)
        tags = bytes(op.raw for op in self.ops)
        header = self.header[:4] + _counts(tags)
        columns = {i: [] for i in range(2, 8)}
        for op in self.ops:
            _validate(op, width)
            for i, q in zip(_WIRE_SECTIONS[len(op.wires)], op.wires):
                columns[i].append(q)
        chunks = [_MAGIC, _HEADER.pack(*header), _REGISTERS, _chunk(1, tags)]
        for tag, values in columns.items():
            chunks.append(_chunk(tag, pack(f"<{len(values)}I", *values)))
        chunks += [_chunk(8, bytes(4*header[8])), _chunk(9, bytes(4*header[9])),
                   _chunk(10, b""), _chunk(11, bytes(8))]
        return b"".join(chunks)

    def stats(self):
        counts = _counts(bytes(op.raw for op in self.ops))
        return dict(qubits=self.header[1], ops=counts[0], toffoli=counts[1],
                    hmr=counts[4], conditional=counts[5])


def check(k, t):
    """Check all addresses in both directions, including every HMR history.

    Data gates in this subset never depend on measurement results. The
    phase polynomial is linear in the fresh outcomes. Its current coefficient
    must vanish before b0 is overwritten, and again at circuit end.
    """
    if not 0 <= k < 15:
        raise ValueError("invalid bank index")
    width = _width(t.header)
    before, after = word(k - 1), word(k)
    prefix = [a | a << N for a in addresses]
    tail = [0] * (width - 46)
    q = prefix + [a | b << N for a, b in zip(before, after)] + tail
    expected = prefix + [b | a << N for a, b in zip(before, after)] + tail
    ones = M | M << N

    def require_zero(mask, label):
        if mask:
            index = one(mask)
            direction = "forward" if index < N else "reverse"
            raise AssertionError(f"bank {k}, {direction}, address {index % N}, {label}")

    phase = 0
    hmr = 0
    for op in t.ops:
        _validate(op, width)
        w = op.wires
        if op.raw == 17:
            q[w[0]] ^= ones
        elif op.raw == 33:
            q[w[1]] ^= q[w[0]]
        elif op.raw == 49:
            q[w[2]] ^= q[w[0]] & q[w[1]]
        elif op.raw == 80:
            require_zero(phase, f"uncancelled phase at HMR {hmr}")
            phase, q[w[0]] = q[w[0]], 0
            hmr += 1
        elif hmr:
            # Before the first HMR, condition bit b0 is zero.
            factor = ones
            for i in w:
                factor &= q[i]
            phase ^= factor
    require_zero(phase, f"uncancelled phase at HMR {hmr}")
    for i, (actual, target) in enumerate(zip(q, expected)):
        require_zero(actual ^ target, f"mismatch on q{i}")


if __name__ == "__main__":
    import sys

    directory = Path(sys.argv[1]) if len(sys.argv) > 1 else inner.root
    total = 0
    for bank in range(15):
        data = (directory / f"angle_k_{bank}.kmb").read_bytes()
        circuit = NativeKMB.parse(data)
        if data != circuit.to_bytes():
            raise ValueError(f"bank {bank} did not round trip")
        check(bank, circuit)
        total += circuit.stats()["toffoli"]
        print(bank, circuit.stats(), flush=True)
    print(f"PASS, {30*N} transitions, {total} paid")

