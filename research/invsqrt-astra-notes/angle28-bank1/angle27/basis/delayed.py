"""Compute the lifetime bound for low nonlinear coordinates over all 15 hyperplanes."""
from core import *
P=json.load(open('shearmatch1.json'))
B=span([85,102,120,68,80,96,64])
groups={}
for z in range(1,16):
 groups[z]=[j for j,(a,b,s)in enumerate(P) if not (express(B,a)&(z<<3)).bit_count()%2 and not (express(B,b)&(z<<3)).bit_count()%2]
best=max(groups,key=lambda z:len(groups[z]))
assert best==10
G=groups[best]
def low(u):
 x,y,z=u&1,(u>>1)&1,(u>>2)&1
 return [x,y,z,x*y,y*z,(x^(x*y))*z,x*z]
# First 3 low nonlinear products available, the last one deferred.
T=trans([sum(t<<j for j,t in enumerate(low(x)))for x in range(8)],7)
B0=span(T[:6]);B1=span(T)
assert len(B0)==6 and len(B1)==7
def fits(i):
 a,b,s=P[i]
 return not proj(B0,a<<1)[0] and not proj(B0,b<<1)[0]
assert G==[i for i in range(len(P))if fits(i)]
for i,(a,b,s)in enumerate(P):
 for c in [a,b]:
  m=express(B0 if i in G else B1,c<<1)
  for x in range(8):
   assert ((c<<1)>>x)&1==val(m,low(x))
# Verify mixed products for arbitrary high bits, not only observed ones.
for i,(a,b,s)in enumerate(P):
 Bk=B0 if i in G else B1
 p=express(Bk,a<<1);q=express(Bk,b<<1)
 for x in range(8):
  for g in (0,1):
   for h in (0,1):
    assert ((val(p,low(x))^g)&(val(q,low(x))^h))==((((a<<1)>>x&1)^g)&(((b<<1)>>x&1)^h))
chain=[]
for k in range(1,5):
 S=span(T[:3+k])
 ids=[i for i,(a,b,s)in enumerate(P) if not proj(S,a<<1)[0] and not proj(S,b<<1)[0]]
 assert len(ids)==[1,12,38,95][k-1]
 assert not chain or set(chain[-1]['pairs']).issubset(ids)
 for i in ids:
  for mask in P[i][:2]:
   for x in range(8):
    assert val(express(S,mask<<1),low(x))==((mask<<1)>>x&1)
 chain.append(dict(nonlinear=k,pairs=ids))
align=[]
for k in range(30,39):
 first=[W[2*j+h] for j in G[:k] for h in (0,1)]
 rest=[W[2*j+h] for j in range(len(P)) if j not in G[:k] for h in (0,1)]
 align.append(dict(k=k,first_rank=len(span(R+first)),future_rank=len(span(R+rest))))
data=dict(chain=chain,planes=groups,best=best,first38=G,available=['x','y','z','xy','yz','(x XOR xy)z'],delayed='xz',low_fixed=8*190,mixed_fixed=95*8*4,cut=align)
Path('delayed.json').write_text(json.dumps(data,indent=1))
print('PASS',len(G),data['mixed_fixed'],align)
