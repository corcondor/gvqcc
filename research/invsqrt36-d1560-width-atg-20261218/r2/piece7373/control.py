import json
import numpy as np
J=json.load(open('care.json')); care=J['care']; fv=np.array(J['f'],dtype=np.uint8)
CAREMASK=0
for i in care: CAREMASK|=(1<<i)
pts=np.arange(32); varv=[((pts>>k)&1).astype(np.uint8) for k in range(5)]
def tt2mask(v):
    r=0
    for i in range(32):
        if v[i]: r|=(1<<i)
    return r
AFF=[]
for l0 in range(2):
    for bs in range(32):
        v=np.full(32,l0,dtype=np.uint8)
        for k in range(5):
            if (bs>>k)&1: v^=varv[k]
        AFF.append(tt2mask(v))
AFF=sorted(set(AFF))
basis=[];piv=[]
for A in AFF:
    r=A&CAREMASK
    for p,bv in zip(piv,basis):
        if (r>>p)&1: r^=bv
    if r: h=r.bit_length()-1; piv.append(h); basis.append(r)
def red(v):
    r=v&CAREMASK
    for p,bv in zip(piv,basis):
        if (r>>p)&1: r^=bv
    return r
P1set={}
for i in range(64):
    for j in range(i,64): P1set.setdefault(AFF[i]&AFF[j],(i,j))
def search2(target_tt, want_first=True):
    T=tt2mask(target_tt); RT=red(T); hits=[]
    for p1,(ia,ib) in P1set.items():
        r1=red(p1)
        for al in (0,1):
            if RT ^ (r1 if al else 0)==0: hits.append(('1AND',ia,ib,al))
        cand=[(AFF[li]^(p1 if g else 0),li,g) for g in (0,1) for li in range(64)]
        for cv,li,g in cand:
            for dv,lj,d in cand:
                r2=red(cv&dv)
                for al in (0,1):
                    if RT ^ (r1 if al else 0) ^ r2==0:
                        hits.append(('2AND',ia,ib,li,g,lj,d,al))
                        if want_first: return hits
    return hits
a,b,c,e,m = varv
tests={
 'abc (deg3, must be FOUND)': (a&b&c),
 'ab^cm (deg2, must be FOUND)': ((a&b)^(c&m)),
 '(a^b)(c^e)(1^m) (deg3, must be FOUND)': ((a^b)&(c^e)&(m^1)),
 'abcm (deg4 on full cube, care-set test)': (a&b&c&m),
 'abce (deg4)': (a&b&c&e),
 'f itself': fv,
}
for nm,tt in tests.items():
    h=search2(np.asarray(tt,dtype=np.uint8))
    print('%-44s -> %s' % (nm, (('FOUND '+str(h[0])) if h else 'none')))
# also: 3 ANDs realize f?  (the circuit does it) -- confirm via explicit construction
P1=(a&b)                     # 7373
P2=((c^e)&(P1^1))            # 7376
P3=(m&(P2^1^e))              # 7380
out=P2^P3
print('explicit 3-AND reconstruction equals f on the care set:', all(out[i]==fv[i] for i in care))
