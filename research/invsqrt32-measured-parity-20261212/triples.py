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
    # Three-control flag with a scratch line released immediately.
    # Erasing t costs an average of 1/2 paid via a conditional CCZ.
    # There is one such flag per forward block and two per sign block.
    def triple(self, a, b, c, scratch, t):
        return [cc(a,b,scratch), cc(scratch,c,t)] + self.erase(scratch,a,b)

    def erase_triple(self,t,a,b,c):
        coin=self.fresh()
        return [f'HMR q{t} b{coin}',f'CCZ q{a} q{b} q{c} if b{coin}']

    def add(self, block, last=False):
        pre, ctrl = prepare(block)
        a,b,c,d,e = ctrl[:5]
        h = [f'X q{a}', f'X q{d}', f'X q{e}'] + conj(ctrl[5:], d,e) + [cc(20,d,a)]
        self.ops += pre + self.triple(a,b,c,20,19) + [cc(d,e,20)] + h + [cc(19,a,18)]
        if last:
            self.m = self.fresh()
            self.ops += ['PHASE', f'HMR q18 b{self.m}', f'CZ q19 q{a} if b{self.m}']
        self.ops += h[::-1] + self.erase(20,d,e) + self.erase_triple(19,a,b,c) + pre[::-1]

    def sign(self, block):
        pre, ctrl = prepare(block)
        a,b,c,d,e,f,g,h = ctrl[:8]
        tmp = [f'X q{d}', f'X q{g}', f'X q{h}'] + conj(ctrl[8:], g,h) + [cc(20,g,d)]
        self.ops += pre + self.triple(a,b,c,20,18) + self.triple(d,e,f,20,19) + [cc(g,h,20)]
        self.ops += tmp + [f'CCZ q18 q19 q{d}'] + tmp[::-1]
        self.ops += self.erase(20,g,h) + self.erase_triple(19,d,e,f) + self.erase_triple(18,a,b,c) + pre[::-1]


def emit(parent, plan, dest):
    source = parent_lines(parent)
    assert source[11529] == 'X q31' and source[11664] == 'X q33'
    assert source[11710] == 'HMR q20 b529'
    assert all('q20' not in op.split() for op in source[11664:11710])
    blocks = plan['blocks']
    assert blocks
    for block in blocks:
        assert len(block) >= 9 and all(not ((v >> 18) & 7) for v, _ in block)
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
                expected_extra_paid=counts[0] + counts[1] / 2 - len(blocks) + 0.5)


if __name__ == '__main__':
    print(json.dumps(emit(sys.argv[1], json.loads(Path(sys.argv[2]).read_text()), sys.argv[3]), indent=2))
