"""Find an already measured classical predicate that makes one branch affine."""
import argparse
from itertools import combinations
import json
from pathlib import Path

import kickmix
import sym
from expected import count
from merge_accumulator import put,quotient
from temporal_scan import Gate,Tape


def samples(tape,g,single=False):
    active=tape.guard(g)
    candidates=[]
    if not active:
        return candidates
    for bit in list(tape.bits)[-18:]:
        yes=tape.bits[bit]&active
        no=tape.one^tape.bits[bit]
        if not yes or yes==active:
            continue
        for flip,branch in enumerate((yes,no&active)):
            if branch.bit_count()<sample_threshold:
                continue
            result=solve(tape,g,branch,single)
            if result is not None:
                candidates.append((bit,flip,result,branch.bit_count()))
    return candidates


def solve(t,g,scope,all_live):
    w=g.wires
    q=t.q
    if g.op=='CCZ':
        goal=scope&q[w[0]]&q[w[1]]&q[w[2]]
        sources=range(36) if all_live else w
        signatures=[((),scope)]+[((i,),scope&q[i]) for i in sources]
        signatures.extend(((i,j),scope&q[i]&q[j]) for i,j in combinations(sources,2))
        basis={}
        for i,(_,f) in enumerate(signatures):
            put(basis,f,1<<i)
        remaining,code=quotient(basis,goal)
        if not remaining:
            return dict(phase=[signatures[j][0] for j in range(len(signatures)) if code>>j&1])
        return None
    is_swap=g.op=='CSWAP'
    endpoints=w[-2:] if is_swap else w[-1:]
    combined=q[w[1]]^q[w[2]] if is_swap else q[w[1]]
    goal=scope&q[w[0]]&combined
    basis={}
    put(basis,scope,1<<36)
    for i,v in enumerate(q):
        if i not in endpoints:
            put(basis,v&scope,1<<i)
    for swap,test in [(0,goal),(1,goal^(scope&combined))] if is_swap else [(0,goal)]:
        remaining,code=quotient(basis,test)
        if not remaining:
            return dict(mask=code,swap=swap)
    return None


def exact(t,g,bit,flip,result):
    v=t.bits.get(bit,{})
    if flip:
        v=sym.add(sym.ONE,v)
    active=sym.mul(t.guard(g),v)
    w=g.wires
    q=t.q
    if g.op=='CCZ':
        value={}
        for wires in result['phase']:
            term=sym.ONE
            for i in wires:
                term=sym.mul(term,q[i])
            value=sym.add(value,term)
        goal=sym.mul(sym.mul(q[w[0]],q[w[1]]),q[w[2]])
    else:
        value=sym.ONE if result['mask']>>36 else {}
        for i in range(36):
            if result['mask']>>i&1:
                value=sym.add(value,q[i])
        combined=sym.add(q[w[1]],q[w[2]]) if g.op=='CSWAP' else q[w[1]]
        if result['swap']:
            value=sym.add(value,combined)
        goal=sym.mul(q[w[0]],combined)
    return bool(active) and not sym.mul(active,sym.add(goal,value))


def emit(g,bit,flip,result,predicate):
    route=[]
    if g.guard:
        route.append(f'PUSH_CONDITION if {g.guard}')
    route.append(f'BIT_INVERT {predicate} if {bit}')
    if flip:
        route.append(f'BIT_INVERT {predicate}')
    route.append(f'PUSH_CONDITION if {predicate}')
    if g.op=='CCZ':
        for wires in result['phase']:
            route.append(' '.join([['NEG','Z','CZ'][len(wires)],*[f'q{q}' for q in wires]]))
    else:
        if result['swap']:
            route.append(f'SWAP q{g.wires[-2]} q{g.wires[-1]}')
        for target in g.wires[-2:] if g.op=='CSWAP' else g.wires[-1:]:
            if result['mask']>>36:
                route.append(f'X q{target}')
            route.extend(f'CX q{i} q{target}' for i in range(36) if result['mask']>>i&1)
    route.append('POP_CONDITION')
    route.append(f'BIT_INVERT {predicate}')
    route.append(' '.join([g.op,*[f'q{i}' for i in g.wires]])+f' if {predicate}')
    if g.guard:
        route.append('POP_CONDITION')
    return route


def main():
    a=argparse.ArgumentParser(description=__doc__)
    a.add_argument('parent',type=Path)
    a.add_argument('output',type=Path)
    a.add_argument('--sample',type=int,default=4096)
    a.add_argument('--all-quadratic',action='store_true')
    args=a.parse_args()
    global sample_threshold
    sample_threshold=max(12,args.sample//128)
    text=str(kickmix.Circuit.from_file(str(args.parent))).splitlines()
    rows=text[23:];ops=[Gate.read(i,s) for i,s in enumerate(rows)]
    taped=Tape(args.sample)
    coins={g.pos:taped.coin(g.pos) for g in ops if g.op=='HMR'}
    prospects={}
    for g in ops:
        if g.op in ('CCX','CCZ','CSWAP'):
            explanations=samples(taped,g,args.all_quadratic)
            if explanations:
                prospects[g.pos]=sorted(explanations,key=lambda a:-a[-1])
        taped.apply(g,coins,False)
    print('sample prospects',len(prospects),flush=True)
    certified={}
    if prospects:
        t=Tape(0)
        coins={g.pos:t.coin(('HMR',g.pos)) for g in ops if g.op=='HMR'}
        for g in ops[:max(prospects)+1]:
            for bit,flip,res,score in prospects.get(g.pos,()):
                if exact(t,g,bit,flip,res):
                    certified[g.pos]=(bit,flip,res,score)
                    print('certified',g.pos,rows[g.pos],bit,flip,res,flush=True)
                    break
            t.apply(g,coins,False)
    if certified:
        new=[]
        for i,g in enumerate(ops):
            if i in certified:
                pred=f'b{22300+len(new)}'
                assert all(pred not in text.split() for text in rows)
                new.extend(emit(g,*certified[i][:3],pred))
            else:
                new.append(rows[i])
        kickmix.Circuit('\n'.join(text[:23]+new)+'\n').to_file(str(args.output),format='kmb')
    receipt=dict(sample=args.sample,prospect_positions=list(prospects),certificate=certified,
                 parent=count(str(args.parent)),candidate=count(str(args.output)) if certified else None)
    args.output.with_suffix('.json').write_text(json.dumps(receipt,indent=2)+'\n')
    print(receipt,flush=True)


if __name__=='__main__':main()
