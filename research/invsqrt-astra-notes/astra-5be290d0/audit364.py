"""Audit the exact pulse and mixed-derivative identities for the e23f6231 KMB. No public verifier needed."""
from kq364Proof import *
from collections import Counter
from fractions import Fraction
from itertools import product
K=['']+read('child333.kmb')
assert sha('child333.kmb')==PARENT
Q=[{0:plane(i)}for i in range(22)]+[{}for _ in range(14)]
B=[{}for _ in range(6112)]
q,b,*_=replace(K[1:12928],Q,B,12927)
assert not any(k for x in q for k in x)
assert all(b[i]==symbol(i) for i in (325,330,331,2147))
assert all(not b[i]for i in (1354,1380,1382,1365,1767,6101,6102,6103))
def trace(raw):
    s=[p.get(0,0)for p in q];bb=[sum((raw&k)==k for k in z)%2 for z in b]
    result={};cond=1;stack=[]
    for i in range(12928,13568):
        a=K[i].split();g=a[0]
        if g=='POP_CONDITION':cond=stack.pop();continue
        use=cond
        if 'if'in a:
            use&=bb[int(a[-1][1:])]
            a=a[:-2]
        if g=='PUSH_CONDITION':stack.append(cond);cond=use;continue
        if not use:continue
        if i in [12928,12983,13019,13081,13092,13417,13444,13475,13476]:result[i]=s[:]
        p=[int(z[1:])for z in a[1:]]
        if g=='BIT_INVERT':bb[p[0]]^=1
        elif g=='HMR':j,t=p;bb[t]=(raw>>t)&1;s[j]=0
        elif g=='X':s[p[0]]^=mask
        elif g=='CX':s[p[1]]^=s[p[0]]
        elif g=='CCX':s[p[2]]^=s[p[0]]&s[p[1]]
        elif g=='SWAP':j,t=p;s[j],s[t]=s[t],s[j]
        else:assert g in ('Z','CZ','CCZ','NEG')
    assert not stack
    return result
A=trace((1<<325)|(1<<331)|(1<<2147)|(1<<1354))
B=trace(1<<1365)
P=A[12928];entry=A[12983];x=A[13019];X=A[13092];Y=B[13476];J=B[13444]
S=P[23];K0=P[9];r=K0^((K0^P[21])&P[26]);F=entry[23];y=P[15]
assert S^r^P[18]^y==F
assert B[13417][23]==F^B[13417][9]
assert A[13081][9]==B[13475][9]==mask^Y[27]^(Y[1]&y)
assert X[14]==Y[7]^Y[20]
h=mask^Y[34]^Y[35]^Y[16]^((Y[26]^Y[16])&(Y[16]^Y[7]))
assert X[23]==h==mask^J[34]^J[35]^J[7]^(J[26]&J[16])
assert h==x[23]^mask^x[9]^x[21]^x[7]
assert not any(X[i]^Y[i]for i in range(36) if i not in [7,14,23])
print('PASS all',N,'pulse identities; supports S r F y h:',*[v.bit_count()for v in (S,r,F,y,h)])
def val(s,vals):
    return reduce(int.__and__,(vals[int(z[1:])]for z in s.split()[1:]if z.startswith('q')),mask)
def phase(v,t,a):
    q=v[:]
    q[21]^=q[7]
    return reduce(int.__xor__,[val(s,q) for s in K[13019:13054] if t]+[val(s,q)for s in K[13055:13057]if a],0)
# Differentiate along the temporary C coordinate before L13017. No reachability assumptions.
w=[0]*36
axes=(9,12,14,16,18,21,23,26,30,34,35)
for j,i in enumerate(axes):w[i]=sum(((m>>j)&1)<<m for m in range(1<<len(axes)))
def dc(t,a):
    p=phase(w,t,a);w[7]=(1<<2048)-1
    p^=phase(w,t,a);w[7]=0
    return p
assert dc(1,0)==((1<<2048)-1)^w[23]^w[26]
assert dc(0,1)==((1<<2048)-1)^w[23]
assert dc(1,1)==w[26]
w[7]=w[14]^(w[34]&w[26])
assert (w[7]&w[26])==((w[14]^w[34])&w[26])
print('PASS all 2048 abstract linear contexts, derivative wrt C for (t,a)=10,01,11')
# Branch cost deltas relative to e23f. Conditional distributions are under the independent raw HMR convention.
ds=Counter()
for a,t,j,u,v,m in product([0,1],repeat=6):
    g=a|t
    e23=4+u*(7+2*m)if g else 3+4*u+5*v+v*(1-u)
    f6=e23 if g else 3+u*(8+2*m)-(1-j)
    new=f6-(a&t&j)
    ds[e23-f6,f6-new]+=1
assert sum(k*n for (k,_),n in ds.items())==12
assert sum(k*n for (_,k),n in ds.items())==8
print('PASS 64 coupled raw cases. Delta e23-f6=3/16; matched mixed branch would contribute another 1/8.')
