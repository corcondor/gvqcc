import sys, json, itertools
import numpy as np
sys.path.insert(0,'C:/Users/81808/.openclaw/gvqcc/isq36/p14203/tools')
import invsim as S
Qa=np.load('Qa.npy'); Qb=np.load('Qb.npy'); u=S.unpack
a=u(Qa[18]); b=u(Qa[7]); c=u(Qa[15]); e=u(Qa[1]); m=u(Qa[14])
D = (u(Qb[24]) ^ u(Qa[24])).astype(np.uint8)
VN=['a','b','c','e','m']
idx=(a.astype(np.uint32))|(b.astype(np.uint32)<<1)|(c.astype(np.uint32)<<2)|(e.astype(np.uint32)<<3)|(m.astype(np.uint32)<<4)
cnt=np.bincount(idx,minlength=32); ones=np.bincount(idx,weights=D.astype(np.float64),minlength=32)
care=[i for i in range(32) if cnt[i]>0]
miss=[i for i in range(32) if cnt[i]==0]
fv=np.zeros(32,dtype=np.uint8)
for i in care: fv[i]= 1 if ones[i]>0 else 0
print('care set size',len(care),'missing tuples',[(i,{'a':i&1,'b':(i>>1)&1,'c':(i>>2)&1,'e':(i>>3)&1,'m':(i>>4)&1}) for i in miss])
# total count check
print('sum of care counts',int(cnt.sum()),'== NX',S.NX)

# ---- ANF of f extended by the hand formula on ALL 32 points (f = (c^e)(ab^1)(1^m) ^ m ^ m*e) ----
def bits(i): return (i&1,(i>>1)&1,(i>>2)&1,(i>>3)&1,(i>>4)&1)
full=np.zeros(32,dtype=np.uint8)
for i in range(32):
    A,B,Cv,E,M=bits(i)
    full[i]= (((Cv^E)&((A&B)^1)&(M^1)) ^ M ^ (M&E))&1
print('hand formula agrees with measured f on every care tuple:', all(full[i]==fv[i] for i in care))

def anf(tt):
    t=tt.copy()
    for k in range(5):
        step=1<<k
        for i in range(32):
            if i & step: t[i]^=t[i^step]
    return t
A5=anf(full)
mons=[]
for i in range(32):
    if A5[i]:
        s=''.join(VN[k] for k in range(5) if (i>>k)&1)
        mons.append(s if s else '1')
print('ANF of the natural extension of f:', ' ^ '.join(mons))
print('degree of that extension:', max(bin(i).count('1') for i in range(32) if A5[i]))

# ---- exact minimum degree over the care set ----
# basis = monomials of degree<=d, restricted to care points; is f|care in the span?
care=np.array(care)
def mono_vec(mask):
    v=np.ones(len(care),dtype=np.uint8)
    for k in range(5):
        if (mask>>k)&1: v &= ((care>>k)&1).astype(np.uint8)
    return v
def in_span(vecs, target):
    rows=[int(''.join(map(str,v[::-1])),2) for v in vecs]
    t=int(''.join(map(str,target[::-1])),2)
    piv={}
    for r in rows:
        x=r
        while x:
            h=x.bit_length()-1
            if h in piv: x^=piv[h]
            else: piv[h]=x; break
    x=t
    while x:
        h=x.bit_length()-1
        if h in piv: x^=piv[h]
        else: return False,len(piv)
    return True,len(piv)
fc=fv[care]
for d in range(0,6):
    vecs=[mono_vec(mk) for mk in range(32) if bin(mk).count('1')<=d]
    ok,rk=in_span(vecs,fc)
    print('deg<=%d : #monomials=%2d  rank over care=%2d  f representable: %s'%(d,len(vecs),rk,ok))
json.dump(dict(care=[int(x) for x in care],miss=miss,f=[int(x) for x in fv]),open('care.json','w'))
