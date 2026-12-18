import sys, numpy as np, time
sys.path.insert(0,'C:/Users/81808/.openclaw/gvqcc/isq36/p14203/tools')
sys.path.insert(0,'.')
import invsim as S
from alg import Alg
Qa=np.load('Qa.npy'); Qb=np.load('Qb.npy'); u=S.unpack
a,b,c,e,m=u(Qa[18]),u(Qa[7]),u(Qa[15]),u(Qa[1]),u(Qa[14])
f=(u(Qb[24])^u(Qa[24])).astype(np.uint8)
z=u(Qa[9])^u(Qa[24])
# control: 5 entry vars only
A5=Alg([a,b,c,e,m],f,['a','b','c','e','m'])
print('5-var: care=%d/32 determined=%s mindeg=%s'%(len(A5.care),A5.determined,A5.mindeg()))
# enriched with z = q9^q24
A6=Alg([a,b,c,e,m,z],f,['a','b','c','e','m','z'])
print('6-var (+z=q9^q24): care=%d/64 determined=%s mindeg=%s'%(len(A6.care),A6.determined,A6.mindeg()))
t0=time.time(); sols,nprog,nP1=A6.search2(first_only=False)
print('  complete 2-AND enumeration: %d programs, %d distinct P1, %d solutions  (%.0fs)'%(nprog,nP1,len(sols),time.time()-t0))
for s in sols[:5]:
    print('   ',s,' A=%s B=%s L1=%s L2=%s'%(A6.aff_str(s['A']),A6.aff_str(s['B']),A6.aff_str(s.get('L1',0)),A6.aff_str(s.get('L2',0))))
