"""Machine-check pulse, residual support and causal dictionary with full input bitsets and formal HMR."""
from kq484Proof import *
from kq484Build import guards,patch
from functools import reduce
def rank(xs):
    db={}
    for x in xs:
        while x and x.bit_length() in db:x^=db[x.bit_length()]
        if x:db[x.bit_length()]=x
    return len(db)
def lit(x):return {0:x}if x else {}
R=0x7ff8;D=0x50e8;A=1<<7;B14=1<<13
def check(p='child394.kmb',n='child484.kmb'):
    assert sha(p)==PARENT
    K=['']+read(p);c=read(n)
    assert patch(K)==c
    assert sha(n)=='450d89f3d28aa06c991eb4b0458c2bedc40119292f04c7ecbb5c90bbe40836e7'
    Q=[{0:plane(i)}for i in range(22)]+[{}for _ in range(14)]
    B=[{}for _ in range(6112)]
    Q,B,*_=replace(K[1:4111],Q,B,4110)
    assert Q[30]==lit(R) and mul(Q[30],add(one,add(Q[19],Q[2])))==lit(D)
    print('L4111: q30=R=0x7ff8, R*(1+q19+q2)=0x50e8, x=',[i+1 for i in indices(D)])
    A0=4111;C0=4111;U,T=Q,B;F={};Rots=[];Rots1=[]
    for l in [4112,4122,4123,4151,4157,4164,4171,4550,6409,6583,7128,7136,7151,7178,7236,7273,7297,7302,7312,7319]:
        m=l+4-5*(l>7302)+4*(l>7312)
        Q,B,f,r,*_=replace(K[A0:l],Q,B,0)
        U,T,g,t,*_=replace(c[C0-1:m-1],U,T,0)
        F=add(F,add(f,g));Rots+=r;Rots1+=t
        d={i:add(x,y)for i,(x,y)in enumerate(zip(Q,U))if x!=y}
        assert B==T and all(not any(val)for val in d.values())
        print('L',l,'before (unconjugated ends):', {i:hex(z[0])for i,z in d.items()})
        if l in (4112,4122):assert d=={7:lit(D)}
        if l==4122:assert mul(lit(D),Q[21])==lit(A)
        if l==4123:assert d=={7:lit(D),23:lit(A)}
        if l==4550:assert d=={i:lit(A)for i in [25,29,31]}
        if l in (6409,7128,7297,7302):assert d=={i:lit(A)for i in [25,29]}
        if l==7297:assert U[15]==lit(R)
        if l==7302:assert mul(Q[15],add(Q[3],Q[32]))==lit(A^B14)
        if l==7312:assert mul(Q[15],Q[16])==mul(U[15],U[16])==lit(B14)
        A0,C0=l,m
    assert Q==U and B==T and Rots==Rots1
    assert F=={**{1<<g:A for g in guards},1<<1694:D}
    assert all(B[g]==symbol(g) for g in guards+[1694])
    assert Q[15]==lit(R) and not any(any(row)for row in Q)
    values=[row.get(0,0)&R for row in Q]
    assert rank(values)==12
    assert R^values[3]^values[31]==A and values[10]^values[25]^values[33]==D
    U,T,H,rot,v,*_=replace(c[C0-1:C0-1+36],U,T,0)
    assert Q==U and B==T and H==F and not rot and not v
    assert c[C0-1+36:]==K[7319:]
    print('Phase before repair:',[(indices(key),hex(x))for key,x in sorted(F.items())])
    print('PASS rank 12 with R on q15. Direct end formulas: 0x80=R*(1+q3+q31), 0x50e8=R*(q10+q25+q33).')
    print('PASS on all',N,'inputs, formal HMR. Input masks are bit x-1. Unchanged tail; no early or overwritten guard used.')
if __name__=='__main__':check(*sys.argv[1:])
