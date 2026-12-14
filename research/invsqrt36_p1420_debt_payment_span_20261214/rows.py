ops = [l.rstrip('\n').split('\t')[1] for l in open('ops.txt')]
DIV = {'q35', 'q16', 'q34', 'q18', 'q15', 'q14', 'q1'}
CAR = {'q21', 'q27', 'q23'}
rows = []
cur = None
for k in range(2780, 6300):
    t = ops[k].split()
    if t[0] != 'CCX':
        continue
    a, b, c = t[1], t[2], t[3]
    if a in DIV or b in DIV:
        r = b if a in DIV else a
        d = a if a in DIV else b
        if cur is None or d == 'q35':
            # new row starts with divisor bit 0 (q35); find the carry-in: the CX source just before
            cin = None
            for j in range(k - 1, k - 6, -1):
                u = ops[j].split()
                if u[0] == 'CX' and u[2] == a:
                    cin = u[1]; break
            cur = dict(start=k, cin=cin, rem=[r], div=[d], tgt=[c]); rows.append(cur)
        else:
            cur['rem'].append(r); cur['div'].append(d); cur['tgt'].append(c)
    else:
        if cur is not None:
            cur.setdefault('extra', []).append((k, a, b, c))
for i, r in enumerate(rows):
    print(i, r['start'], 'cin', r['cin'], 'rem', ' '.join(r['rem']), '| div', ' '.join(r['div']), '| extra', r.get('extra', [])[:3])
