"""Front-end adapters and full circuit checks. Original circuit by Syed Asad Ali."""
from build import *
from emit import erase,V1,V2
def bind2():
    # T5 becomes a free sign from T7+A*(T3+T7) after folding into A.
    return s[19919:20157]+['CX q25 q17','HMR q25 b2703','Z q8 if b2703','CZ q17 q30 if b2703','CZ q17 q8 if b2703']+erase(2)
def controls():
    # Invert the CNOT-only layer symbolically so we can conditionally accumulate
    # q0 and q3 at its input using only the wires at its output.
    q=[1<<j for j in range(36)]
    for row in reversed(s[19956:20078]):
        g,p,t=row.split();assert g=='CX';q[int(t[1:])]^=q[int(p[1:])]
    return [f'CX q{j} q7 if b{b}' for b,m in [(2701,q[0]),(2702,q[3]),(519,8),(520,8)] for j in range(36) if m>>j&1]
def ready():
    # b2705 = OR(b2701,b2702,b519 XOR b520), starting from zero
    assert not set(['b2703','b2704','b2705'])&set(' '.join(s).split())
    return ['BIT_INVERT b2704 if b519','BIT_INVERT b2704 if b520','BIT_INVERT b2705']+neg(2701,neg(2702,neg(2704,['BIT_INVERT b2705'])))
def bind1(shared=True):
    # Generate T8 and T4 instead of the parent's T2 and T5. Keep T5+T6 in q25.
    U={**V1,31:56,28:146,9:0,25:0,29:0}
    q=[s[i] for i in range(19928,20078) if i not in (19931,19937,19946,19951)]
    q+=recode(raw,U)
    q+=['CX q30 q31','CCX q28 q31 q9','CX q30 q31','CX q31 q9',
        'X q28','CCX q28 q8 q25','X q28','CX q28 q25',
        'CX q9 q31','CX q25 q28','CX q31 q28','SWAP q28 q25','SWAP q25 q31']
    # q31=B=T2+T6 and q25=T5+T6. T2=T3(1+B), T5=A(T3+T7).
    six=['Z q31','Z q30','CZ q30 q31']
    q+=['HMR q25 b2703']+[g+' if b2703' for g in six+['Z q8','CZ q17 q8','CZ q17 q30']]
    for i in range(20106,20157):
        if i in [20108,20111]:q+=[z+' if '+s[i].split()[-1] for z in ['Z q9']+six]
        elif i in (20116,20122):continue
        elif i in (20131,20135,20139):q+=['CZ q30 q17']
        elif i in (20132,20136,20140):continue
        elif i>=20142 and s[i]=='Z q31':q+=six
        elif i>=20142 and s[i] in ('Z q25','CZ q25 q31'):continue
        else:q.append(s[i])
    body=erase(1)
    q+=ready()
    w=controls()
    if not shared:
        return q+w+['X q31','CCZ q7 q31 q30 if b2705','X q31']+w[::-1]+body
    # Split B when a=1 or the earlier data-linear phase is active. In the
    # latter histories pay that phase with CZ on the same temporary T2.
    assert body[0]=='HMR q17 b2410' and body[1]=='PUSH_CONDITION if b2410'
    assert body[2:8]==['X q31','CCX q31 q30 q25','X q31','CX q25 q31','SWAP q31 q25','POP_CONDITION']
    q+=body[:1]+neg(2705,['BIT_INVERT b2705 if b2410'])
    q+=['PUSH_CONDITION if b2705']+body[2:8]+w+['CZ q31 q7 if b2705']+w[::-1]
    return q+[r.replace('PUSH_CONDITION if b2410','PUSH_CONDITION if b2705').replace('BIT_INVERT b2410','BIT_INVERT b2705') for r in body[8:]]
if __name__=='__main__':
    certify('linked1_36',bind1())
    certify('linked2_36',bind2())
