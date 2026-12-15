from kq622 import *
from kq581Build import linear
def equations():
 xx=[4*i for i in range(4,16)]
 good=[k for k in range(36) if k not in [13,17,28,14,15,18]]
 q0=[1<<j for j in range(36)]
 def vec(x):return tuple(k for k in sl(x))
 F=[]
 for i,g,p,h,q,b in replay(xx,0,6587):
    if i==6413:V=q[:]
    if i<6417 or not h:continue
    if g=='CX':q0[p[1]]^=q0[p[0]]
    if g=='CCX'and i in (6437,6524,6552):
       a,b,t=p;F.append((q0[a],q0[b],q[a],q[b]))
    if i in (6463,6586):
       j=p[1];A0=q0[j];Z=q[j]
       if i==6463:ff=[(Z,A0,F)];F=[]
       else:ff.append((Z,A0,F))
    if g=='HMR':q0[p[0]]=0
 for Z,A,F in ff:print(hex(Z),vec(A),[(vec(a),vec(b))for a,b,c,d in F])
 def expr(D,A,F):return (D&A).bit_count()%2*M^reduce(int.__xor__,[((c^(M if (a&D).bit_count()&1 else 0))&(d^(M if (b&D).bit_count()&1 else 0)))^(c&d)for a,b,c,d in F],0)
 def target(D):return [M^Z^expr(D,A,F)for Z,A,F in ff]
 def diff(V):return sum((((w^(M if w&1 else 0))>>1)&2047)<<(11*j)for j,w in enumerate(V))
 w=diff(target(0));cols=[w^diff(target(1<<j))for j in good];u,ker=linear(cols,w)
 print('dof',len(ker),'rank',len(basis(cols)),'part',u)
 T=lambda z:sum(1<<good[j]for j in sl(z))
 hits=[[0,3,6,11,19,20],[0,2,3,4,6,19,20,22,24,25,29,31,33]]
 for H in hits:print(H,'res',target(sum(1<<i for i in H)))
 linearFF=[a for w,B,pp in ff for a in [B]+[x for f,g,_,_ in pp for x in (f,g)]]
 return good,ff,target,T(u),[T(i)for i in ker],linearFF
if __name__=='__main__':equations()
def candidates(n=3):
 good,ff,target,z,ker,eq=equations()
 from itertools import combinations
 C=[]
 for size in range(1,n+1):
   for vv in combinations(good,size):
    d=sum(1<<j for j in vv)
    if all((d&z).bit_count()%2==0 for z in eq):C.append(vv)
 print('num',len(C),'first',C[:50],flush=True)
 return C
if __name__=='__main__':candidates(4)
