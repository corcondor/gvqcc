"""Jointly synthesize adjoining rows of early36 by computing a mixed carry.
Original builder Syed Asad Ali. See NOTICE. Indices exclude the register declaration.
"""
from pathlib import Path
import kickmix, sys, json
sys.path.insert(0,'base')
from expected import count
from itertools import combinations
from functools import reduce
import operator
from collections import defaultdict
def gf_solve(cols,y):
    D={}
    for j,x in enumerate(cols):
        m=1<<j
        while x and (v:=D.get(x.bit_length())):
            x^=v[0];m^=v[1]
        if x:D[x.bit_length()]=(x,m)
    m=0
    while y and (v:=D.get(y.bit_length())):
        y^=v[0];m^=v[1]
    return None if y else m
def truth():
    # A=q35, B=q29, C=q25, D=q24, E=q16 at cut 9426.
    # c1=(1+D)+AB, c2=c1(1+C)+EC. d1 is the carry into row 3 cell 2.
    o=(1<<128)-1
    A,B,C,D,E,e,g=[sum(((j>>k)&1)<<j for j in range(128)) for k in range(7)]
    a0=A^D^o; d0=B^a0^e^g
    u0=C^E^e^g^d0
    d1=d0^((a0^d0)&u0)
    c2=((o^D^(A&B))&(o^C))^(E&C)
    data=[o,A,B,C,D,E,e,g,d1]
    qterms=[(i,j) for i in range(len(data)) for j in range(i,len(data)) if i==0 or i<j]
    Q=[data[i]&data[j] for i,j in qterms]
    fix=c2^d1
    assert gf_solve(Q,fix)==None
    results={}
    for p in range(1,16):
        # Nonempty masks on four specified functions, before liveness and cost checks.
        W=[A&B,c2^((o^D)^(A&B)),d1^d0, (B^e^g)&(E^d0)]
        P=reduce(operator.xor,(w for k,w in enumerate(W) if (p>>k)&1))
        sol=gf_solve(Q+[P&v for v in data],fix)
        if sol!=None:
            results[str(p)]=[j for j in range(len(data)) if sol>>(len(Q)+j)&1]
    assert '1' in results
    return dict(symbols=['1','A','B','C','D','E','e','g','d1'],tested_assignments=128,
                free_quadratic_only=False,product_space=['AB','c2+c1','d1+d0','(B+e+g)(E+d0)'],
                possible_L_by_nonzero_mask=results,selected='AB * C',note='Algebraic candidates only. The emitted bridge pays for ABC under the mixed HMR. Other masks are not costed.')
def cx(x,y):return f'CX {x} {y}'
def patch(s,j):
    i=9344+125*j
    p=s[i:i+130]
    assert p[0].startswith('CCX q35 ') and p[82].startswith('HMR q9 ')
    B,C,Y=[p[z].split()[2] for z in (0,6,16)]
    bit,bit2=p[9].split()[-1],p[128].split()[-1]
    m=p[82].split()[-1]
    assert p[14]==cx('q15',Y) and p[129]==cx('q14',Y)
    # Drop the early b432 sign. Undo the injection of c2 after z2's final use.
    out=p[:9]+p[10:82]+[cx('q9',Y),cx('q9','q14')]+p[92:125]
    # The first product of the new row accumulates into c2, yielding w1.
    out+=[x.replace('q14','q9') for x in p[125:128]]
    out+=[cx('q9',Y),f'Z q9 if {bit}',cx('q9','q14')]
    # q14=d1. Only the xor bit drives the d1 coefficient.
    out+=[f'BIT_INVERT {bit2} if {bit}',f'Z q14 if {bit2}',f'BIT_INVERT {bit2} if {bit}']
    # HMR(w1) contributes c2+d1. Undo only the affine shear on ABCD,
    # reuse the expression from the polynomial certificate, restore the basis.
    relevant={'q35',B,C,p[1].split()[1]}
    undo=[x for x in p[92:125][::-1] if x.split()[-1] in relevant]
    out+=[p[82],p[83],'Z q14']+undo+p[84:91]+undo[::-1]+[p[91]]
    return i,i+130,out
def generate(path,idx,out):
    raw=str(kickmix.Circuit.from_file(path)).splitlines()
    s=raw[23:];w=s.copy()
    for j in sorted(idx,reverse=True):
        a,b,v=patch(s,j);w[a:b]=v
    kickmix.Circuit('\n'.join(raw[:23]+w)+'\n').to_file(out,format='kmb')
    return count(out)
if __name__=='__main__':
    r=truth()
    r['pair']=generate('early36.kmb',[0],'bridge_pair36.kmb')
    r['chain']=generate('early36.kmb',range(11),'bridge_chain36.kmb')
    print(json.dumps(r,indent=2))
