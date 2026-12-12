"""Threshold erasure for the early36 circuit by Syed Asad Ali.

Use erase(1) or erase(2) in place of instructions [20157,20293).
The caller must complete earlier phase corrections and supply the stated
basis with q25 clean. T10 is preserved for the original suffix.
"""
V1={13:512,17:273,31:34,8:64,28:128,30:4,9:8,25:0}
V2={13:512,17:273,31:40,8:64,28:128,30:4,9:2,25:0}
PAIRS={1:(3,0),2:(19,4),3:(5,6),4:(11,2),5:(33,10),6:(20,12),
       7:(35,26),8:(34,16),9:(18,21)}
def cond(i,seq):
    return [f'PUSH_CONDITION if b{i}']+seq+['POP_CONDITION']
def neg(i,seq):
    return [f'BIT_INVERT b{i}']+cond(i,seq)+[f'BIT_INVERT b{i}']
def cx(p,q):return f'CX q{p} q{q}'
def hmr(p,b):return f'HMR q{p} b{b}'
def pair(i,op,last,bit=None):
    x,y=PAIRS[i]
    inv=[f'X q{x}',f'X q{y}']
    return inv+[f'{op} q{x} q{y}{last}'+('' if bit is None else f' if b{bit}')]+inv[::-1]
def unit(i,nextq,bit=None):
    return pair(i,'CCZ',f' q{nextq}',bit)
def joint(i,j,nextq,toggle,free,coin):
    """Correct T_i + b_toggle T_(j-1) from T_j, where j-i is 2 or 3."""
    assert j-i in (2,3)
    x,y,z,t=free
    out=[]
    for k,r in zip(range(i,j),free):
        out+=pair(k,'CCX',f' q{r}')
    if j-i==3:
        out+=[f'CCX q{x} q{y} q{t}']
        u,v=t,z
    else:u,v=x,y
    inv=f'X q{u} if b{toggle}'
    out+=[inv,f'CCZ q{u} q{v} q{nextq}',inv]
    if j-i==3:
        out+=[hmr(t,coin+3),f'CZ q{x} q{y} if b{coin+3}']
    for k,r in zip(range(i,j),free):
        out+=[hmr(r,coin+k-i)]+pair(k,'CZ','',coin+k-i)
    return out
def erase(version,wires=None,spare=25):
    assert version in (1,2)
    if wires is None:wires=[13,17,31,8,28,30,9]
    U,A,M,V,W,R,D=wires
    assert len(set([*wires,spare]))==8
    a,b,c,d,e,f,g=2410,1620,2412,2413,2415,1625,2417
    if version==1:
        # M = T2 + T6, R = T3, D = T4.
        # If a = 1, split T2 = (1 + M) T3, then leave T6 in spare.
        two,four,six=M,D,spare
        out=[hmr(A,a)]
        out+=cond(a,[f'X q{M}',f'CCX q{M} q{R} q{spare}',f'X q{M}',
                    cx(spare,M),f'SWAP q{M} q{spare}'])
    else:
        # M = T4 + T6, D = T2. T4 = A (T7 + M + T2) + T7 + M.
        two,four,six=D,spare,M
        out=[cx(M,V),cx(V,four),cx(D,V),f'CCX q{A} q{V} q{four}',
             cx(D,V),cx(M,V),cx(four,M),hmr(A,a)]
    out+=unit(1,two,a)+[hmr(two,b)]+unit(2,R,b)+[hmr(R,c)]+unit(3,four,c)+[hmr(four,d)]
    free=[A,two,R,four]
    # Complete d T4 + a T5 via T6, then e T6 via T7.
    split=cond(d,joint(4,6,six,a,free,2715))+neg(d,unit(5,six,a))
    split+=[hmr(six,e)]+unit(6,V,e)
    if version==1:
        # With a=0, M was measured as T2 + T6. The remaining debt is d T4 + b T6.
        joined=cond(d,joint(4,7,V,b,free,2717))+neg(d,unit(6,V,b))
        out+=cond(a,split)+neg(a,joined)
    else:out+=split
    out+=[hmr(V,f)]+unit(7,W,f)+[hmr(W,g)]
    out+=cond(g,joint(8,10,U,a,free,2721))+neg(g,unit(9,U,a))
    return out
