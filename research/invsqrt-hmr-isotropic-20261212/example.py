"""Synthesize three complete KickMix circuits with identical (fixed-angle) output.
Bits q0..4 = a,y0,y1,z0,z1.  All four flag values must reach the phase layer.
"""
import json
from pathlib import Path
from fractions import Fraction
import kickmix
from solver import factor, alt, bits
from kmb import read
from cost import cost

edges=[(0,2),(0,3),(1,2),(1,3)]

def leaf(s):
    pairs,tail=factor(alt(4,[edges[b] for b in bits(s)]))
    assert not tail
    gates=[]
    for l,r in pairs:
        u,v=[list(bits(m)) for m in (l,r)]
        assert set(u).isdisjoint(v)
        pre=[f'CX q{j+1} q{part[0]+1}' for part in (u,v) for j in part[1:]]
        gates+=pre+[f'CCZ q0 q{u[0]+1} q{v[0]+1}']+pre[::-1]
    return gates

def decision_tree(prefix=0,depth=0):
    if depth==4:
        return leaf(prefix)
    left,right=decision_tree(prefix,depth+1),decision_tree(prefix|(1<<depth),depth+1)
    if left==right:
        return left
    inv=f'BIT_INVERT b{depth}'
    def when(condition):
        if not condition:
            return []
        return [f'PUSH_CONDITION if b{depth}']+condition+['POP_CONDITION']
    return when(right)+([inv]+when(left)+[inv] if left else [])

def compile_example(mode):
    ops=[f'APPEND_TO_REGISTER q{i} r0' for i in range(5)]+['REGISTER r0 "x"']
    def clear_row(i):
        return [f'HMR q5 b{4+i}',f'CZ q0 q{i+1} if b{4+i}']
    for i in range(2):
        ops.append(f'CCX q0 q{i+1} q5')
        for j in range(2):
            ops.append(f'CCX q5 q{j+3} q{6+2*i+j}')
        if i==0 or mode!='keep':
            ops+=clear_row(i)
    # A fixed phase that couples all four flags. Preserve the computed data.
    ops+=['Z_POW q6 0.0625','Z_POW q7 0.03125','Z_POW q8 0.015625','Z_POW q9 0.0078125',
          'CX q6 q9','CX q7 q9','CX q8 q9','Z_POW q9 0.00390625',
          'CX q8 q9','CX q7 q9','CX q6 q9']
    ops+=[f'HMR q{6+j} b{j}' for j in range(4)]
    if mode=='separate':
        ops+=[f'CCZ q0 q{1+i} q{1+j} if b{k}' for k,(i,j) in enumerate(edges)]
    elif mode=='tree':
        ops+=decision_tree()
    elif mode=='keep':
        # Store the LAST row product in q5 through the flag uncomputation.
        # The remaining nonzero row is one parity, requiring at most one CCZ.
        ops+=['CZ q5 q3 if b2','CZ q5 q4 if b3',
              'CX q3 q4 if b0','CCZ q0 q1 q4 if b1','CX q3 q4 if b0',
              'BIT_INVERT b1','PUSH_CONDITION if b1','CCZ q0 q1 q3 if b0',
              'POP_CONDITION','BIT_INVERT b1']+clear_row(1)
    else:
        raise ValueError(mode)
    return ops

def verify(path):
    h,g,r=read(Path(path).read_bytes())
    assert h[2]==10
    executions=0
    for x in range(32):
        for tape in range(64):
            q=x
            b=0
            stack=[True]
            turns=0
            measured=set()
            for o,w,m,c,a in r:
                code=o&127
                enabled=stack[-1] and (c is None or b>>c&1)
                if code==1:
                    if c is None:
                        stack.pop()
                    else:
                        stack.append(enabled)
                    continue
                if not enabled:
                    continue
                if code==66:
                    b^=1<<m
                elif code==80:
                    assert m not in measured
                    measured.add(m)
                    coin=tape>>m&1
                    b=(b&~(1<<m))|(coin<<m)
                    turns+=(coin&(q>>w[0]))<<127
                    q&=~(1<<w[0])
                elif code in (33,49):
                    if all(q>>i&1 for i in w[:-1]):
                        q^=1<<w[-1]
                elif code in (32,48):
                    if all(q>>i&1 for i in w):
                        turns+=1<<127
                elif code==19:
                    if q>>w[0]&1:
                        turns+=int.from_bytes(a,'little')
                else:
                    raise ValueError(code)
            flag=(x&1)&((x>>1)^(x>>2))&((x>>3)^(x>>4))
            assert q==x and len(measured)==6 and stack==[True]
            desired = (flag<<119) + sum(((x&1)&(x>>(i+1))&(x>>(j+1))) << (123-b)
                                       for b,(i,j) in enumerate(edges))
            assert turns%(1<<128)==desired
            executions+=1
    C=cost(r)
    return dict(total_paid=C['paid'],repair_paid=str(Fraction(C['paid'])-6),
                width=h[2],op_count=len(r),general_angles=5,exact_cases=executions)

if __name__=='__main__':
    report={}
    for name in ('separate','tree','keep'):
        path='example_'+name+'.kmb'
        kickmix.Circuit('\n'.join(compile_example(name))+'\n').to_file(path,format='kmb')
        report[name]=verify(path)
    print(json.dumps(report,indent=2))
