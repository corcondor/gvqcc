import json, collections, re
ops = {}
for l in open('ops.txt', encoding='utf8'):
    i, t = l.rstrip('\n').split('\t', 1); ops[int(i)] = t
pt = {int(k): v for k, v in json.load(open('per_tof.json')).items()}
A, B = 11400, 13408
stack = []
# reconstruct condition context from the start (stack balance) - PUSH/POP are balanced inside blocks
tot = collections.Counter(); cnt = collections.Counter(); trig = collections.Counter()
defs = collections.defaultdict(list)
rows = []
for k in range(0, B):
    t = ops[k]; name = t.split()[0]
    m = re.search(r' if (b\d+)', t)
    if name == 'PUSH_CONDITION':
        stack.append(m.group(1)); continue
    if name == 'POP_CONDITION':
        stack.pop(); continue
    if k < A: continue
    if name == 'BIT_INVERT':
        b = t.split()[1]; defs[b].append(('1' if not m else m.group(1)) + ('@%s' % '&'.join(stack) if stack else ''))
    if name in ('CCX', 'CCZ', 'CSWAP'):
        p = pt.get(k, None)
        c = [x for x in stack] + ([m.group(1)] if m else [])
        tot['all'] += p; cnt[p] += 1
        if p < 1:
            trig[' & '.join(c)] += p
        rows.append((k, p, t, c))
print('region [%d,%d): toffoli-class ops %d, expected paid %.4f' % (A, B, len(rows), tot['all']))
print('by prob:', sorted(cnt.items(), reverse=True))
print('conditional paid %.4f in %d ops' % (sum(p for _, p, _, _ in rows if p < 1), sum(1 for r in rows if r[1] < 1)))
seg = collections.defaultdict(float)
for k, p, t, c in rows: seg[(k // 250) * 250] += p
print('paid per 250-op window:', ' '.join('%d:%.2f' % (a, s) for a, s in sorted(seg.items())))
print('top triggers (expected paid):')
for c, s in trig.most_common(40): print('  %-28s %.3f' % (c, s))
print('defs of trigger bits (BIT_INVERT in region):')
used = set(x for c in trig for x in c.split(' & ') if x)
for b in sorted(used, key=lambda s: int(s[1:])):
    if b in defs: print('  %s <- %s' % (b, ' ^ '.join(defs[b])))
