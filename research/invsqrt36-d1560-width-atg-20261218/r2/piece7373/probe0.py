import sys, os, json
sys.path.insert(0, 'C:/Users/81808/.openclaw/gvqcc/isq36/p14203/tools')
import invsim as S
C = S.load('C:/Users/81808/.openclaw/gvqcc/isq36/incoming_d1560/strict_d1560.kmb')
print('nq', C.nq, 'nb', C.nb, 'nops', len(C.ops))
for k in range(7366, 7404):
    ln, name, a, bb, cond, n = C.ops[k]
    print(k, ln, name, a, bb, cond)
