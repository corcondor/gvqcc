"""Exact threshold on both sides of the arithmetic run. Input is strict_d1560.kmb."""
from proof import states,pack
import numpy as np
import csv
from pathlib import Path
D=[35,16,34,21,18,1,27]
Y=[23,26,8,20,12,33,10]
Q,_=states()
a=np.unique(pack(Q[18220],D+[7]+Y[:6]))
b=np.unique(pack(Q[21034],D+[7]+Y))
def reverse6(z):
    r=np.arange(64,dtype=np.uint32)
    rv=sum(((r>>i)&1)<<(5-i) for i in range(6))
    return rv[z]
s=a%128
y=reverse6(a>>8)
h=(a>>7)&1
T=(8192*s)//(128+s)
assert not np.any(h^(((y+T)>>6)&1))
print('L18220',len(a),'formula matches all')
def write_allowed(name,s,y,h):
    with open(name,'w') as f:
        for d in range(128):
            hit=s==d
            choices=[t for t in range(128)
                if not np.any(((((y[hit]+t)>>6)&1)^h[hit]))]
            assert choices
            print(len(choices),*choices,file=f)
    for d in (0,1):
        assert np.count_nonzero(s==d)==64
        assert int(h[s==d].sum())==63*d
write_allowed('allowed_before.dat',s,y,h)

H=set(map(int,b))
collisions=[]
for k in range(1,128):
    collisions.append(sum((z^128^(k<<8)) in H for z in H)//2)
print('L21034 unsplit',len(b),'dropping q10 ambiguous pairs',collisions[63])
print('Y-only one-dimensional kernels with no conflicting h',
      [k for k,n in enumerate(collisions,1)if not n])
assert [k for k,n in enumerate(collisions,1)if not n]==[126]
assert {1793,18305}<=H and collisions[63]==1
z=b>>8
z^=((z>>1)&1)*126
z=(z&1)+((z>>2)<<1)
z=reverse6(z^61)
z^=(z>>5)*31
# Direct formula in physical qubit coordinates, from most to least significant.
qb={k:(b>>(8+i))&1 for i,k in enumerate(Y)}
p=qb[23]^qb[26]
u=[1^qb[23],1^p^qb[8],p^qb[20],p^qb[12],p^qb[33],p^qb[10]]
assert np.array_equal(z,sum(x<<(5-i) for i,x in enumerate(u)))
r=np.unique((b%256)+(z<<8))
assert len(r)==4984
s=r%128
y=r>>8
h=(r>>7)&1
write_allowed('allowed_after.dat',s,y,h)
out=[]
for d in range(128):
    t0=8192*d//(128+d)
    hit=s==d
    allowed=[t for t in range(-64,64) if not np.any(
        ((((y[hit].astype(int)+t+t0)>>6)&1)^h[hit]))]
    assert allowed and len(allowed)==max(allowed)-min(allowed)+1
    offset=min(allowed,key=abs)
    out.append((d,int(hit.sum()),t0%128,min(allowed),max(allowed),offset,(t0+offset)%128))
ts=np.array([x[-1]for x in out],dtype=np.uint32)
bad=(h^(((y+ts[s])>>6)&1))
assert not np.any(bad)
print('L21034 after quotient',len(r),'threshold matches all')
print('corrections to original table',sum(x[-2]!=0 for x in out))
with open('threshold.csv','w') as f:
    w=csv.writer(f)
    w.writerow(['S','states_after','T_before','min_shift','max_shift','chosen_shift','T_after'])
    w.writerows(out)
