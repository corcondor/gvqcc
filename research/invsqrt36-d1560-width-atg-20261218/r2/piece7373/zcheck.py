import sys, json
import numpy as np
sys.path.insert(0,'C:/Users/81808/.openclaw/gvqcc/isq36/p14203/tools')
import invsim as S
Qa=np.load('Qa.npy'); Qb=np.load('Qb.npy'); u=S.unpack
a,b,c,e,m=u(Qa[18]),u(Qa[7]),u(Qa[15]),u(Qa[1]),u(Qa[14])
idx=(a.astype(np.uint32))|(b.astype(np.uint32)<<1)|(c.astype(np.uint32)<<2)|(e.astype(np.uint32)<<3)|(m.astype(np.uint32)<<4)
cnt=np.bincount(idx,minlength=32); care=[i for i in range(32) if cnt[i]>0]
VN=['a','b','c','e','m']
def anf32(tt):
    t=tt.copy()
    for k in range(5):
        st=1<<k
        for i in range(32):
            if i&st: t[i]^=t[i^st]
    return t
def show(name, v):
    s=np.bincount(idx,weights=v.astype(np.float64),minlength=32)
    det=all((s[i]==0 or s[i]==cnt[i]) for i in care)
    print('%-12s ones=%8d  determined by (a,b,c,e,m): %s'%(name,int(v.sum()),det))
    if det:
        tt=np.zeros(32,dtype=np.uint8)
        for i in care: tt[i]=1 if s[i]>0 else 0
        # minimal-degree ANF over care: use the natural-extension-free view -> print value table on care
        print('   care-set table:', {i:int(tt[i]) for i in care})
        return tt
    return None
z=u(Qa[9])^u(Qa[24])
tz=show('q9^q24', z)
show('q9', u(Qa[9])); show('q24', u(Qa[24]))
# minimal degree of z over the care set
if tz is not None:
    carea=np.array(care); pts=carea
    def mono(mask,p):
        v=np.ones(len(p),dtype=np.uint8)
        for k in range(5):
            if (mask>>k)&1: v&=((p>>k)&1).astype(np.uint8)
        return v
    def in_span(vecs,t):
        piv={}
        for v in vecs:
            x=int(''.join(map(str,v[::-1])),2)
            while x:
                h=x.bit_length()-1
                if h in piv: x^=piv[h]
                else: piv[h]=x; break
        x=int(''.join(map(str,t[::-1])),2)
        while x:
            h=x.bit_length()-1
            if h in piv: x^=piv[h]
            else: return False
        return True
    tc=tz[carea]
    for d in range(0,6):
        vs=[mono(mk,pts) for mk in range(32) if bin(mk).count('1')<=d]
        print('   z: deg<=%d representable over care: %s'%(d,in_span(vs,tc)))
    A=anf32(tz)
    print('   one exact ANF of z (natural extension with non-care=0):',' ^ '.join((''.join(VN[k] for k in range(5) if (i>>k)&1) or '1') for i in range(32) if A[i]))
