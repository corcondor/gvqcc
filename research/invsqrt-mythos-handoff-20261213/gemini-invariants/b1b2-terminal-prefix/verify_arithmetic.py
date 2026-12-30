"""Independent finite arithmetic identities, not a KMB or paid proof."""
from itertools import product
def coefficient(a,b,c,d,e,g):
    p1=(a^b^d)&(a^g)
    p2=(b^c^d)&(1^c^d^g^p1)
    p3=(c^e)&(e^g^p1^p2)
    p4=d&(1^d^e^p3)
    bits=[1^a^b^d^g,1^b^c^d^g^p1,c^e^g^p1^p2,1^d^e^p3,1^d^e^p3^p4]
    return sum(x<<i for i,x in enumerate(bits))
def F(a,b,c,d,e,g):
    return 29+a+4*e+(1+2*d)*(b+2*c)+5*d+g
if __name__=='__main__':
    rows=list(product((0,1),repeat=6))
    for r in rows:
        assert coefficient(*r)==(F(*r)-2)%32
        for H in range(32):
            for k in range(1,5):
                m=1<<k
                low=(H%m-F(*r))%m
                t=(F(*r)+m-1-H%m)//m
                assert (H-F(*r))%32==low+m*((H//m-t)%(32//m))
    def rank(cols):
        B={}
        for x in cols:
            while x:
                p=x.bit_length()-1
                if p not in B:B[p]=x;break
                x^=B[p]
        return len(B)
    vs=[(1<<64)-1]+[sum(r[i]<<j for j,r in enumerate(rows)) for i in range(6)]
    ts=[sum(((coefficient(*r)>>i)&1)<<j for j,r in enumerate(rows)) for i in range(5)]
    assert rank(vs+ts)-rank(vs)==4
    for h,c,d,a in product((0,1),repeat=4):
        C=((h+c+1)//2)^(((h^c^1)+d+a)//2)
        assert C==1^(h&(1^c^d^a))^((1^c^d)&(1^d^a))
    print('PASS: 64 coefficient words, 8192 prefix cases, 16 terminal cases; coefficient quotient rank4')
