"""Combine several candidates (each = parent + local edits) into one circuit.

usage: python -X utf8 -I combine.py PARENT.kmb OUT.kmb CAND1.kmb [CAND2.kmb ...] [--base BASE.kmb]
Each candidate's parent->candidate hunks are re-applied onto the running result (start = BASE or PARENT).
A hunk (with CTX lines of context) must fall inside a block that is identical between PARENT and the running
result, else CONFLICT (exit 2).  Classical bits introduced by a candidate that are already used in the running
result are renumbered to never-used bit numbers below the register size.  The result must still be checked with
invsim.check / estimate (semantic interactions between candidates are NOT detected here).
"""
import sys, re, difflib
sys.path.insert(0, 'C:/Users/81808/.openclaw/gvqcc/isq36/p14203/tools')
import invsim as S

CTX = 3
BIT = re.compile(r'\bb(\d+)\b')


def bits_of(lines):
    out = set()
    for l in lines:
        out.update(int(m) for m in BIT.findall(l))
    return out


def apply_one(P, Q, R, nb, tag):
    pq = difflib.SequenceMatcher(None, P, Q, autojunk=False).get_opcodes()
    pr = difflib.SequenceMatcher(None, P, R, autojunk=False).get_opcodes()
    eq = [(i1, i2, j1) for t, i1, i2, j1, j2 in pr if t == 'equal']

    def map_range(a, b):
        for i1, i2, j1 in eq:
            if i1 <= a and b <= i2:
                return j1 + (a - i1)
        return None

    newbits = bits_of(Q) - bits_of(P)
    usedR = bits_of(R)
    clash = sorted(newbits & usedR)
    mapping = {}
    if clash:
        taken = usedR | bits_of(Q) | bits_of(P)
        free = (b for b in range(nb) if b not in taken)
        for b in clash:
            mapping[b] = next(free)
        print('  %s: renumber clashing new bits %s' % (tag, mapping))

    def ren(line):
        return BIT.sub(lambda m: 'b%d' % mapping.get(int(m.group(1)), int(m.group(1))), line) if mapping else line

    edits = []
    for t, i1, i2, j1, j2 in pq:
        if t == 'equal':
            continue
        a, b = max(0, i1 - CTX), min(len(P), i2 + CTX)
        t0 = map_range(a, b)
        if t0 is None:
            print('CONFLICT: %s hunk parent[%d,%d) not inside an unchanged block of the running result' % (tag, i1, i2))
            sys.exit(2)
        edits.append((t0 + (i1 - a), t0 + (i2 - a), [ren(x) for x in Q[j1:j2]]))
    R = list(R)
    for s, e, new in sorted(edits, key=lambda x: -x[0]):
        R[s:e] = new
    print('  %s: %d hunks applied' % (tag, len(edits)))
    return R


def main(argv):
    base = None
    if '--base' in argv:
        i = argv.index('--base'); base = argv[i + 1]; argv = argv[:i] + argv[i + 2:]
    pp, out, cands = argv[0], argv[1], argv[2:]
    PC = S.load(pp)
    P = PC.lines
    R = S.load(base).lines if base else list(P)
    for c in cands:
        R = apply_one(P, S.load(c).lines, R, PC.nb, c)
    sha = S.build_from_lines(R, out)
    print('wrote', out, 'sha256', sha, 'lines', len(R))


if __name__ == '__main__':
    main(sys.argv[1:])
