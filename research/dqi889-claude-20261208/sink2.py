"""Exact, helper-free removal of repeated Toffolis, also conditional ones, then the CCZ pass of sink.py.

  1. CCX(a,b,t) whose product a&b already sits on a wire u != t     -> CX u t   (same place, same condition)
  2. CCX(a,b,t) and another CCX(x,y,u) with x&y = a&b, no gate reading or overwriting t in between
        -> the XOR into t moves there:  CX u t; CCX x y u; CX u t     (adds u_before + u_after = x&y to t)
     The host runs whenever the removed gate ran (its conditions are a subset, bits unchanged in between).
  3. sink.run: CCZ phases moved onto Toffolis that compute their product.
usage: run(src_kmx, dst_kmx) -> stats
"""
import bisect
import collections
import os

import sink
from sink import AND, ONE


def _weight(S):
    return 0.5 ** len(S)


def held_ccx(src, dst):
    edit = {}
    st = collections.Counter()
    t = sink.Trace(src)
    holders = t.holders
    for L, op, qs, vs, S, first, cond, block in t:
        if op != 'CCX':
            continue
        Z = AND(vs[0], vs[1])
        target = qs[2]
        tail = ' if %s\n' % cond if cond else '\n'
        if Z == 0:
            edit[L] = ''
            st['zero'] += 1
        elif Z == ONE:
            edit[L] = 'X %s%s' % (target, tail)
            st['to_x'] += 1
        else:
            u = min((w for w in holders.get(Z, ()) if w != target), key=lambda w: int(w[1:]), default=None)
            if u is None:
                continue
            edit[L] = 'CX %s %s%s' % (u, target, tail)
            st['held'] += 1
        st['saved_x4'] += int(round(4 * _weight(S)))
    with open(src) as f, open(dst, 'w') as g:
        for L, line in enumerate(f):
            e = edit.get(L)
            g.write(line if e is None else e)
    return dict(st)


def measured_ccx(src, dst):
    """CCX(a,b,t) ... HMR t m with nothing else reading t: the XOR only shows up as the phase m*a*b."""
    st = collections.Counter()
    open_ccx = collections.defaultdict(list)        # target -> [(line, value a, value b, S)] since t was last read
    edit, after = {}, collections.defaultdict(list)
    lastuse = {}                                     # wire -> last measurement line whose new CZ reads it
    t = sink.Trace(src)
    holders = t.holders

    def on_read(L, wires, op, bits, block):
        for w in wires:
            pend = open_ccx.pop(w, None)
            if not pend or op != 'HMR':
                continue
            m = bits[0]
            for P, va, vb, S, pfirst in pend:
                if not block <= S or not quiet(S, pfirst, L):
                    continue
                wa = min((q for q in holders.get(va, ()) if q != w), key=lambda q: int(q[1:]), default=None)
                wb = min((q for q in holders.get(vb, ()) if q != w), key=lambda q: int(q[1:]), default=None)
                if wa is None or wb is None or lastuse.get(w, -1) >= P:
                    continue          # (an earlier rewrite read w while this XOR would be missing from it)
                lastuse[wa] = lastuse[wb] = L
                edit[P] = ''
                gate = 'CZ %s %s if %s' % (wa, wb, m) if wa != wb else 'Z %s if %s' % (wa, m)
                gate += chr(10)
                for b in sorted(S - block):
                    gate = chr(10).join(('PUSH_CONDITION %s' % b, gate + 'POP_CONDITION', ''))
                after[L].append(gate)
                st['moved_to_phase'] += 1
                st['saved_x4'] += int(round(4 * _weight(S)))

    def quiet(bits, lo, hi):
        for b in bits:
            w = t.bitwrites.get(b)
            if w:
                k = bisect.bisect_left(w, lo)
                if k < len(w) and w[k] <= hi:
                    return False
        return True

    t.on_read_full = on_read
    for L, op, qs, vs, S, first, cond, block in t:
        if op == 'CCX' and vs[0] and vs[1]:
            open_ccx[qs[2]].append((L, vs[0], vs[1], S, first))
    with open(src) as f, open(dst, 'w') as g:
        for L, line in enumerate(f):
            e = edit.get(L)
            g.write(line if e is None else e)
            if L in after:
                g.write(''.join(after[L]))
    return dict(st)


def move_ccx(src, dst):
    st = collections.Counter()
    cands = []                                      # [line, qubits, Z, S, first, block, prev read of t, next read of t]
    lastread = {}
    waiting = collections.defaultdict(list)         # wire -> candidates waiting for the next read of their target
    t = sink.Trace(src)

    def on_read(L, wires):
        for w in wires:
            lastread[w] = L
            if w in waiting:
                for k in waiting.pop(w):
                    cands[k][7] = L

    t.on_read = on_read
    for L, op, qs, vs, S, first, cond, block in t:
        if op != 'CCX':
            continue
        Z = AND(vs[0], vs[1])
        if Z == 0 or Z == ONE:
            continue
        target = qs[2]
        waiting[target].append(len(cands))
        cands.append([L, qs, Z, S, first, block, lastread.get(target, -1), 1 << 62])
    bitwrites = t.bitwrites

    def quiet(bits, lo, hi):
        for b in bits:
            w = bitwrites.get(b)
            if w:
                k = bisect.bisect_left(w, lo)
                if k < len(w) and w[k] <= hi:
                    return False
        return True

    byZ = collections.defaultdict(list)
    for k, c in enumerate(cands):
        byZ[c[2]].append(k)
    removed, hosting = set(), set()
    around = collections.defaultdict(list)          # host line -> [(host target, moved target, extra condition bits)]
    delete = set()
    for Z, ks in byZ.items():
        if len(ks) < 2:
            continue
        lines = [cands[k][0] for k in ks]
        for k in sorted(ks, key=lambda k: (-_weight(cands[k][3]), cands[k][0])):
            if k in hosting:
                continue
            L, qs, _, S, first, block, lo, hi = cands[k]
            target = qs[2]
            i, j = bisect.bisect_right(lines, lo), bisect.bisect_left(lines, hi)
            if k in removed:
                continue
            twin = next((h for h in ks[i:j] if h != k and h not in removed and h not in hosting
                         and cands[h][1][2] == target and cands[h][3] == S
                         and quiet(S, min(first, cands[h][4]), max(L, cands[h][0]))), None)
            if twin is not None:
                removed.update((k, twin))
                delete.update((L, cands[twin][0]))
                st['pair_cancelled'] += 2
                st['saved_x4'] += 2 * int(round(4 * _weight(S)))
                continue
            # nearest admissible host inside the window where nothing reads the target
            for n in sorted(range(i, j), key=lambda n: abs(lines[n] - L)):
                h = ks[n]
                if h == k or h in removed:
                    continue
                HL, hq, _, HS, hfirst, hblock, _, _ = cands[h]
                if target in hq or not HS <= S:
                    continue
                if not quiet(S | HS, min(first, hfirst), max(L, HL)):
                    continue
                removed.add(k)
                hosting.add(h)
                delete.add(L)
                around[HL].append((hq[2], target, sorted(S - hblock)))
                st['moved'] += 1
                st['saved_x4'] += int(round(4 * _weight(S)))
                break
    with open(src) as f, open(dst, 'w') as g:
        for L, line in enumerate(f):
            if L in around:
                parts = []
                for u, target, extra in around[L]:
                    s = 'CX %s %s\n' % (u, target)
                    for b in extra:
                        s = 'PUSH_CONDITION %s\n%sPOP_CONDITION\n' % (b, s)
                    parts.append(s)
                blk = ''.join(parts)
                g.write(blk + line + blk)
            elif L in delete:
                continue
            else:
                g.write(line)
    return dict(st)


def run(src, dst):
    a, b, c = str(dst) + '.measured', str(dst) + '.held', str(dst) + '.moved'
    st = dict(measured_ccx=measured_ccx(src, a))
    st['held_ccx'] = held_ccx(a, b)
    st['move_ccx'] = move_ccx(b, c)
    st['ccz'] = sink.run(c, dst)
    os.remove(a)
    os.remove(b)
    os.remove(c)
    return st
