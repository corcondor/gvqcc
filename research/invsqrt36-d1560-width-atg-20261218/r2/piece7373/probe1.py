import sys, os, json
import numpy as np
sys.path.insert(0, 'C:/Users/81808/.openclaw/gvqcc/isq36/p14203/tools')
import invsim as S
from heavy import heavy

PATH='C:/Users/81808/.openclaw/gvqcc/isq36/incoming_d1560/strict_d1560.kmb'
C = S.load(PATH)

# any value-changing conditional op before 7373?
VAL = ('X','CX','CCX','SWAP','CSWAP','HMR','R')
condval = [(k,C.ops[k][1],C.ops[k][4]) for k in range(0,7373) if C.ops[k][1] in VAL and C.ops[k][4]>=0]
print('value-changing conditional ops before 7373:', len(condval), condval[:10])
# PUSH_CONDITION before 7373?
pc = [k for k in range(0,7373) if C.ops[k][1] in ('PUSH_CONDITION','POP_CONDITION')]
print('push/pop condition before 7373:', len(pc))

with heavy('p7373-probe1'):
    r = S.replay(C, snap_ops=(7373, 7400))
Qa = r['snaps'][7373]; Qb = r['snaps'][7400]
del r
chg=[]
for q in range(C.nq):
    same = np.array_equal(S.unpack(Qa[q]), S.unpack(Qb[q]))
    z_in = not S.unpack(Qa[q]).any(); z_out = not S.unpack(Qb[q]).any()
    if not same or z_in or z_out:
        chg.append((q, 'changed' if not same else 'same', 'zero_in' if z_in else '', 'zero_out' if z_out else ''))
print('wires:')
for t in chg: print('  ', t)
np.save('Qa.npy', Qa); np.save('Qb.npy', Qb)
print('saved snapshots')
