"""Re-apply a candidate's edits (parent -> candidate) onto another base circuit (e.g. the 1,419.375 ref).

usage: python -X utf8 -I stack_patch.py PARENT.kmb CANDIDATE.kmb BASE.kmb OUT.kmb
The diff is computed on kickmix text lines. Every changed parent range (plus `CTX` lines of context on each side)
must lie inside a block that is identical between PARENT and BASE; otherwise the hunk is reported as a conflict
and nothing is written. Classical bits newly introduced by the candidate must be unused in BASE.
"""
import sys, re, difflib, hashlib
sys.path.insert(0, 'C:/Users/81808/.openclaw/gvqcc/isq36/p14203/tools')
import invsim as S

CTX = 3


def bits_of(lines):
    out = set()
    for l in lines:
        out.update(int(m) for m in re.findall(r'\bb(\d+)\b', l))
    return out


def main(pp, cp, bp, op):
    P = S.load(pp).lines
    Q = S.load(cp).lines
    T = S.load(bp).lines
    pq = difflib.SequenceMatcher(None, P, Q, autojunk=False).get_opcodes()
    pt = difflib.SequenceMatcher(None, P, T, autojunk=False).get_opcodes()
    eq = [(i1, i2, j1) for tag, i1, i2, j1, j2 in pt if tag == 'equal']

    def map_range(a, b):
        for i1, i2, j1 in eq:
            if i1 <= a and b <= i2:
                return j1 + (a - i1)
        return None

    hunks = [(i1, i2, j1, j2) for tag, i1, i2, j1, j2 in pq if tag != 'equal']
    print('candidate hunks vs parent:', len(hunks))
    edits = []
    for i1, i2, j1, j2 in hunks:
        a, b = max(0, i1 - CTX), min(len(P), i2 + CTX)
        t0 = map_range(a, b)
        print('  parent lines [%d,%d) -> %d new lines; base position %s' % (i1, i2, j2 - j1, None if t0 is None else t0 + (i1 - a)))
        if t0 is None:
            print('CONFLICT: hunk not inside a parent/base identical block'); sys.exit(2)
        edits.append((t0 + (i1 - a), t0 + (i2 - a), Q[j1:j2]))
    newbits = bits_of(Q) - bits_of(P)
    clash = newbits & bits_of(T)
    print('new classical bits in candidate:', sorted(newbits)[:20], '... clash with base:', sorted(clash))
    if clash:
        print('CONFLICT: new bits already used in base'); sys.exit(3)
    R = list(T)
    for s, e, new in sorted(edits, key=lambda x: -x[0]):
        R[s:e] = new
    sha = S.build_from_lines(R, op)
    print('wrote', op, 'sha256', sha, 'lines', len(R))


if __name__ == '__main__':
    main(*sys.argv[1:5])
