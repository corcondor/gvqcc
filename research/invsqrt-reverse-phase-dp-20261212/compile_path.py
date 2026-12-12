"""Emit a complete KMB from a reverse search path, including delayed HMR repairs."""
from pathlib import Path
from itertools import product
from fractions import Fraction
import json
import hashlib
import kickmix
from search import TARGET, solve, outer
from kmb import read
from cost import cost
from bellman import plan as optimize, matrix_rank

def xor_recipe(terms,target):
    # Breadth-first finite linear system over GF(2), unit cost per selected term.
    seen={0:[]}
    front=[0]
    for a in front:
        if a==target:
            return seen[a]
        for term,op in terms:
            b=term^a
            if b not in seen:
                seen[b]=seen[a]+[op]
                front.append(b)
    return None

def parity(mask,offset):
    assert mask in (1,2,3)
    if mask==3:
        return offset,[f'CX q{offset+1} q{offset}']
    return offset+mask-1,[]

def compile_path(plan):
    U,W={},{}
    width=5+plan['helpers']
    todo=list(TARGET)
    nodes=[[]]
    taps=[]
    hmr=0
    debts=[]
    def alloc():
        return min(set(range(5,width))-set(U.values())-set(W.values()))
    def stage():
        # Emit commuting rotations at their first opportunity.
        ops=nodes[-1]
        for f in todo[:]:
            parts=xor_recipe(list(W.items()),f)
            if not parts:
                continue
            todo.remove(f)
            x=parts[0]
            layer=[f'CX q{w} q{x}' for w in parts[1:]]
            ops.extend(layer+[f'Z_POW q{x} {2**(-4-TARGET.index(f)):.8f}']+layer[::-1])
        k=len(nodes)-1
        for f,i in W.items():
            taps.append((f,(k,f'Z q{i}')))
        for u,i in U.items():
            for j in range(2):
                taps.append((outer(u,1<<j),(k,f'CZ q{i} q{3+j}')))
    stage()
    for kind,*args in plan['ops']:
        op=[]
        nodes.append(op)
        if kind=='row':
            u,=args
            y,pre=parity(u,1)
            t=alloc()
            op.extend(pre+[f'CCX q0 q{y} q{t}']+pre[::-1])
            U[u]=t
        elif kind=='flag':
            u,v,g=args
            z,pre=parity(v,3)
            t=W.pop(g) if g else alloc()
            op.extend(pre+[f'CCX q{U[u]} q{z} q{t}']+pre[::-1])
            W[g^outer(u,v)]=t
        elif kind=='cx':
            g,h=args
            t=W.pop(h)
            op.append(f'CX q{W[g]} q{t}')
            W[g^h]=t
        elif kind=='erase_row':
            u,=args
            op.append(f'HMR q{U.pop(u)} b{hmr}')
            for j in range(2):
                if u>>j&1:
                    op.append(f'CZ q0 q{1+j} if b{hmr}')
            hmr+=1
        elif kind=='erase':
            f,=args
            op.append(f'HMR q{W.pop(f)} b{hmr}')
            debts.append((len(nodes)-1,f,hmr))
            hmr+=1
        else:
            raise ValueError(kind)
        stage()
    assert not U and not W and not todo
    # Select linear corrections. If needed, pool a single rank-one residual
    # into the XOR of coins. This extraction is sufficient for the tested optima.
    # Never assume that linear policies attain general adaptive Bellman values.
    schedules=[]
    tail=[]
    for candidate in sorted(range(16),key=lambda m:(matrix_rank(m),m)):
        if matrix_rank(candidate)>1:
            break
        solutions=[]
        for k,f,b in debts:
            usable=[(x,(t,g)) for x,(t,g) in taps if t>=k]
            choices=[]
            for remainder in sorted({0,candidate}):
                recipe=xor_recipe(usable,f^remainder)
                if recipe is not None:
                    choices.append((len(recipe),remainder,recipe))
            if not choices:
                break
            _,res,recipe=min(choices)
            solutions.append((k,f,b,res,recipe))
        if len(solutions)==len(debts):
            break
    else:
        raise ValueError("No simple extraction")
    assert len(solutions)==len(debts)
    coins=[]
    for k,f,b,res,recipe in solutions:
        for t,g in recipe:
            nodes[t].append(f'{g} if b{b}')
        if res:
            coins.append(b)
        schedules.append(dict(stage=k,mask=f,coin=b,terms=recipe,deferred=res))
    if coins:
        u,v=next((u,v) for u,v in product((1,2,3),repeat=2) if outer(u,v)==candidate)
        y,A=parity(u,1)
        z,B=parity(v,3)
        for i in coins[1:]:
            tail.append(f'BIT_INVERT b{coins[0]} if b{i}')
        tail+=A+B+[f'CCZ q0 q{y} q{z} if b{coins[0]}']+B[::-1]+A[::-1]
    nodes.append(tail)
    out=[f'APPEND_TO_REGISTER q{i} r0' for i in range(5)]+['REGISTER r0 "x"']
    for node in nodes:
        out.extend(node)
    return out,schedules

def build():
    result={}
    for n in (2,3,4):
        attempts=[]
        for cap in (6,7,8):
            z=solve(n,cap)
            attempts.append(z)
            if z['paid'] is not None:break
        optimized=optimize(n,z['paid'])
        text,signs=compile_path(optimized)
        name=f'phase{n+5}'
        Path(name+'.kmx').write_text('\n'.join(text)+'\n')
        circuit=kickmix.Circuit('\n'.join(text)+'\n')
        path=Path(name+'.kmb')
        circuit.to_file(str(path),format='kmb')
        buf=path.read_bytes()
        h,regs,rows=read(buf)
        assert h[2]==n+5 and Fraction(cost(rows)['paid'])==optimized['mean']
        result[name]=dict(zero_paid_repair_only=attempts,bellman=optimized,signs=signs,sha256=hashlib.sha256(buf).hexdigest(),
                          width=h[2],cost=cost(rows),reaction_depth=circuit.reaction_depth(),operations=len(rows))
    return result

if __name__=='__main__':
    print(json.dumps(build(),indent=2))
