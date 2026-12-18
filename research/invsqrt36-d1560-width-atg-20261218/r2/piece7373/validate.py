import sys, time, numpy as np
sys.path.insert(0,'C:/Users/81808/.openclaw/gvqcc/isq36/p14203/tools'); sys.path.insert(0,'.')
import invsim as S
from fast2 import Fast
Qa=np.load('Qa.npy'); Qb=np.load('Qb.npy'); u=S.unpack
a,b,c,e,m=u(Qa[18]),u(Qa[7]),u(Qa[15]),u(Qa[1]),u(Qa[14])
f=(u(Qb[24])^u(Qa[24])).astype(np.uint8); z=u(Qa[9])^u(Qa[24])
# positive controls over 5 vars
for nm,tgt in [('abc',(a&b&c)),('(a^b)(c^e)(1^m)',((a^b)&(c^e)&(m^1))),('ab^cm',((a&b)^(c&m)))]:
    F=Fast([a,b,c,e,m],np.asarray(tgt,dtype=np.uint8),['a','b','c','e','m'])
    s=F.search(first_only=True)
    print('control %-18s -> %s'%(nm,'FOUND' if s else 'NONE'))
t0=time.time(); F5=Fast([a,b,c,e,m],f,['a','b','c','e','m']); s5=F5.search()
print('5-var  entry algebra : %d distinct P1, %d membership tests, %d solutions (%.0fs)'%(F5.nP1,F5.ntests,len(s5),time.time()-t0))
t0=time.time(); F6=Fast([a,b,c,e,m,z],f,['a','b','c','e','m','z']); s6=F6.search()
print('6-var  +z=q9^q24     : %d distinct P1, %d membership tests, %d solutions (%.0fs)  [brute force gave 0 of 179,049,816]'%(F6.nP1,F6.ntests,len(s6),time.time()-t0))
