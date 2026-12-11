"""Move b529 earlier to release q20 before the 32-angle selector.
Extends measured.py and the 36Q emitter for the pinned Syed Asad Ali parent.
"""
import hashlib
import json
import sys
from decimal import Decimal as D, getcontext
from fractions import Fraction as F
from pathlib import Path

import kickmix as km

from measured import Network, prepare
from upstream.emit import cc, conj, parent_lines

getcontext().prec = 150


class ThreeWorkspace(Network):
    def add(self, block, last=False):
        # q18 accumulates the XOR. Compute two clean flags in q19 and q20.
        # Within q19=1, a is conditionally clean once complemented. Within
        # q20=1, c,d give two more such wires for conj. Undo all borrowed wires.
        pre, ctrl = prepare(block)
        a, b, c, d = ctrl[:4]
        h = [f'X q{a}', f'X q{c}', f'X q{d}'] + conj(ctrl[4:], c, d) + [cc(20, c, a)]
        self.ops += pre + [cc(a, b, 19), cc(c, d, 20)] + h + [cc(19, a, 18)]
        if last:
            self.m = self.fresh()
            self.ops += ['PHASE', f'HMR q18 b{self.m}', f'CZ q19 q{a} if b{self.m}']
        self.ops += h[::-1] + self.erase(20, c, d) + self.erase(19, a, b) + pre[::-1]

    def sign(self, block):
        # After measuring the XOR, all three scratch lines are clean again.
        pre, ctrl = prepare(block)
        a, b, c, d, e, f = ctrl[:6]
        h = [f'X q{c}', f'X q{e}', f'X q{f}'] + conj(ctrl[6:], e, f) + [cc(20, e, c)]
        self.ops += pre + [cc(a, b, 18), cc(c, d, 19), cc(e, f, 20)]
        self.ops += h + [f'CCZ q18 q19 q{c}'] + h[::-1]
        self.ops += self.erase(20, e, f) + self.erase(19, c, d) + self.erase(18, a, b) + pre[::-1]


def emit(parent, plan, dest):
    source = parent_lines(parent)
    assert source[11529] == 'X q31' and source[11664] == 'X q33'
    assert source[11710] == 'HMR q20 b529'
    assert all('q20' not in op.split() for op in source[11664:11710])
    blocks = plan['blocks']
    assert blocks
    for block in blocks:
        assert len(block) >= 7 and all(not ((v >> 18) & 7) for v, _ in block)
    # The final term's measurement correction costs only one CZ.
    # Assign the largest conjunction to this position.
    blocks = sorted(blocks, key=len)
    ops, counts = ThreeWorkspace().generate(blocks)
    weights = plan['weights'][:]
    theta = D(str(weights.pop())) / D(10**12)
    lines = []
    for n, line in enumerate(source):
        if n in (10983, 11710):
            continue
        if line.startswith('Z_POW') and ' if ' not in line and F(line.split()[-1]).denominator > 4:
            angle = theta if n == 11528 else D(line.split()[2]) / 2 + D(str(weights.pop(0))) / D(10**12)
            wire = 'q18' if n == 11528 else line.split()[1]
            line = f'Z_POW {wire} {D(round(angle*(1 << 75))) / D(1 << 74):f}'
        if n == 11528:
            phase = line
            continue
        if n == 11664:
            # q18,q19 clear; q31 is complemented relative to line 11528.
            # All non-scratch basis values match after complementing it.
            lines.extend([source[11710], 'X q31'])
            lines.extend(phase if op == 'PHASE' else op for op in ops)
            lines.append('X q31')
        lines.append(line)
    assert not weights
    c = km.Circuit('\n'.join(lines) + '\n')
    c.to_file(str(dest), format='kmb')
    return dict(sha256=hashlib.sha256(Path(dest).read_bytes()).hexdigest(),
                ops=len(c), width=c.num_qubits, counts=counts,
                expected_extra_paid=counts[0] + counts[1] / 2)


if __name__ == '__main__':
    print(json.dumps(emit(sys.argv[1], json.loads(Path(sys.argv[2]).read_text()), sys.argv[3]), indent=2))
