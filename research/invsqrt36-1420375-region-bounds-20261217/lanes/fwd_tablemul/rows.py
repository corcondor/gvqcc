# extract non-restoring division rows: flip groups (control, window) and digit outputs (X c; CCX c a d; X c)
import sys
sys.path.insert(0, 'C:/Users/81808/.openclaw/gvqcc/isq36/p14203/fwd_tablemul')
from lib import OPS
T0, T1 = int(sys.argv[1]), int(sys.argv[2])
k = T0
ev = []
while k < T1:
    t = OPS[k].split()
    if t[0] == 'CX':
        c = t[1]; tg = []; j = k
        while j < T1:
            u = OPS[j].split()
            if u[0] == 'CX' and u[1] == c: tg.append(u[2]); j += 1
            elif u[0] == 'X' and j + 1 < T1 and OPS[j + 1].split()[0] == 'CX' and OPS[j + 1].split()[1] == c: tg.append('~' + u[1] if False else u[1]); j += 1
            else: break
        if len(tg) >= 5:
            ev.append((k, 'FLIP', c, tg)); k = j; continue
    if t[0] == 'X' and k + 2 < T1:
        u = OPS[k + 1].split(); w = OPS[k + 2].split()
        if u[0] == 'CCX' and u[1] == t[1] and w[0] == 'X' and w[1] == t[1]:
            ev.append((k + 1, 'DIGIT', u[3], u[1:3]))
    if t[0] == 'CCX':
        ev.append((k, 'CCX', t[3], t[1:3]))
    k += 1
for e in ev:
    if e[1] == 'FLIP': print('%5d FLIP  ctrl %-4s -> %s' % (e[0], e[2], ' '.join(e[3])))
    elif e[1] == 'DIGIT': print('%5d DIGIT -> %s   (from %s)' % (e[0], e[2], ' '.join(e[3])))
