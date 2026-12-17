import sys
sys.path.insert(0, 'C:/Users/81808/.openclaw/gvqcc/isq36/p14203/tools')
import invsim as S
C = S.load('C:/Users/81808/.openclaw/gvqcc/isq36/p14203/parent.kmb')
print('nq', C.nq, 'nb', C.nb, 'nops', len(C.ops))
print('xreg', C.xreg)
hdr = [l for l in C.lines if l.startswith('REGISTER') or l.startswith('APPEND')]
print(len(hdr)); print('\n'.join(hdr[:40]))
