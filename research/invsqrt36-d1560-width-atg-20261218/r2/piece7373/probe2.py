import sys, os, json
import numpy as np
sys.path.insert(0, 'C:/Users/81808/.openclaw/gvqcc/isq36/p14203/tools')
import invsim as S
C = S.load('C:/Users/81808/.openclaw/gvqcc/isq36/incoming_d1560/strict_d1560.kmb')

# push/pop blocks before 7373: do they contain value-changing ops?
VAL = ('X','CX','CCX','SWAP','CSWAP','HMR','R')
depth=0; inblock=[]
for k in range(0,7373):
    nm=C.ops[k][1]
    if nm=='PUSH_CONDITION': depth+=1; continue
    if nm=='POP_CONDITION': depth-=1; continue
    if depth>0 and nm in VAL: inblock.append((k,nm,C.ops[k][2]))
print('depth at 7373 =',depth,' value-changing ops inside push blocks before 7373:',len(inblock), inblock[:10])

Qa=np.load('Qa.npy'); Qb=np.load('Qb.npy')
u=S.unpack
a=u(Qa[18]); b=u(Qa[7]); c=u(Qa[15]); e=u(Qa[1]); m=u(Qa[14])
r=u(Qa[27]); g=u(Qa[21]); t24=u(Qa[24])
print('q27 zero at entry:', not r.any(), ' q21 zero at entry:', not g.any())
D = u(Qb[24]) ^ t24
print('Delta q24 popcount', int(D.sum()), 'of', len(D))

# predicted Delta from hand derivation: (c^e)(ab^1)(1^m) ^ m ^ m*e
pred = ((c^e)&((a&b)^1)&(m^1)) ^ m ^ (m&e)
print('hand-derived Delta matches:', bool(np.array_equal(pred.astype(np.uint8), D.astype(np.uint8))))

# does D depend only on (a,b,c,e,m)?
idx = (a.astype(np.uint32)) | (b.astype(np.uint32)<<1) | (c.astype(np.uint32)<<2) | (e.astype(np.uint32)<<3) | (m.astype(np.uint32)<<4)
cnt = np.bincount(idx, minlength=32)
s1  = np.bincount(idx, weights=D.astype(np.float64), minlength=32)
print('tuple counts / #ones over 5 vars (a,b,c,e,m):')
bad=0
for i in range(32):
    if cnt[i]==0: continue
    v = s1[i]
    det = (v==0) or (v==cnt[i])
    if not det: bad+=1
    print('  %2d a=%d b=%d c=%d e=%d m=%d  n=%8d  ones=%8d  %s'%(i,i&1,(i>>1)&1,(i>>2)&1,(i>>3)&1,(i>>4)&1,cnt[i],int(v),'DET' if det else '*** NOT DETERMINED'))
print('care-set size over 5 vars:', int((cnt>0).sum()), 'of 32 ; non-determined tuples:', bad)
