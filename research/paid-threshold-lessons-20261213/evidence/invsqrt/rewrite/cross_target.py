"""Rebuild multiple output rows of a nonlinear window using a shared product."""
import argparse
from itertools import combinations
from itertools import product
import json
from pathlib import Path

import kickmix
import sym
from expected import count
from merge_accumulator import put, quotient
from temporal_scan import Gate, Tape

W=36
C=1<<W


def bits(mask):
    while mask:
        low=mask&-mask
        yield low.bit_length()-1
        mask^=low


def xor(values,mask):
    out=0
    for i in bits(mask):
        out^=values[i]
    return out


def columns(values):
    pivots={}
    for i,value in enumerate(values):
        put(pivots,value,1<<i)
    return pivots


def affine_rows(inputs, targets, one):
    p={}
    null=[]
    for i in (W,*range(W)):
        value=one if i==W else inputs[i]
        gap,mask=quotient(p,value)
        if gap:
            put(p,value,1<<i)
        else:
            null.append(mask^(1<<i))
    image={}
    put(image,one,C)
    rows=[]
    for f in targets:
        gap,recipe=quotient(image,f)
        if gap:
            new,lift=quotient(p,f)
            if new:
                return None
            put(image,f,lift)
        else:
            if not null:
                return None
            lift=recipe^null.pop()
        rows.append(lift)
    if null or len(image)!=len(p):
        return None
    assert len(columns(rows+[C]))==W+1
    return rows


def linear_ops(rows):
    matrix=[r&(C-1) for r in rows]
    back=[]
    for col in range(W):
        pivot=next(i for i in range(col,W) if matrix[i]>>col&1)
        if pivot!=col:
            matrix[col],matrix[pivot]=matrix[pivot],matrix[col]
            back.append(f'SWAP q{col} q{pivot}')
        for j in range(W):
            if j!=col and matrix[j]>>col&1:
                matrix[j]^=matrix[col]
                back.append(f'CX q{col} q{j}')
    return back[::-1]+[f'X q{i}' for i,r in enumerate(rows) if r&C]


def injection(a,b,d):
    target=next(bits(d))
    target_mask=1<<target
    fan=[f'CX q{target} q{j}' for j in bits(d^target_mask)]
    if ((a&(d^target_mask)).bit_count()&1):a^=target_mask
    if ((b&(d^target_mask)).bit_count()&1):b^=target_mask
    if (a|b)&target_mask:return
    x,y=a&(C-1),b&(C-1)
    if not x or not y or x==y:return
    if not x&~y:
        a,b=b,a
        x,y=y,x
    i=next(bits(x&~y))
    j=next(bits(y))
    basis=columns((x,y,1<<target))
    rows=[0]*W
    rows[i],rows[j],rows[target]=a,b,1<<target
    for q in range(W):
        if rows[q]:continue
        for k in (q,*range(W)):
            if quotient(basis,1<<k)[0]:
                rows[q]=1<<k
                put(basis,1<<k,0)
                break
    prep=linear_ops(rows)
    return fan+prep+[f'CCX q{i} q{j} q{target}']+prep[::-1]+fan[::-1]


def relative_controls(inv,forms,effective):
    return [(quotient(inv,a)[1],quotient(inv,b)[1],d) for (a,b,_),d in zip(forms,effective)]


def choose_joint(old,bare,residual,options):
    for x,y in combinations(options,2):
        directions=[0,0]
        coords={x:1,y:2,x^y:3,0:0}
        for index,r in enumerate(residual):
            label=coords[r]
            for part in bits(label):
                directions[part]|=1<<index
        for combo in product(options[x],options[y]):
            adjusted=[q^xor([row[2] for row in combo],coords[r]) for q,r in zip(old.q,residual)]
            rows=affine_rows(bare.q,adjusted,bare.one)
            if not rows:
                continue
            inv=columns(rows+[C])
            terms=relative_controls(inv,combo,directions)
            sequences=[injection(*s) for s in terms]
            if any(s is None for s in sequences):
                continue
            for first,last in [(0,1),(1,0)]:
                a,b,_=terms[last]
                impact=terms[first][2]
                if (a&impact).bit_count()&1 or (b&impact).bit_count()&1:
                    continue
                return linear_ops(rows)+sequences[first]+sequences[last]
    return None


def plan(old,bare,paid,limit,max_rank):
    if old.bits!=bare.bits or old.stack!=bare.stack or old.stack!=[old.one]:
        return None, -1
    piv=columns(bare.q+[bare.one])
    residual=[quotient(piv,v)[0] for v in old.q]
    unresolved=set(residual)-{0}
    if not unresolved:
        rows=affine_rows(bare.q,old.q,bare.one)
        return (linear_ops(rows) if rows else None),0
    if len(unresolved)>3 or paid<2:
        return None, max(2,len(unresolved))
    if len(unresolved)>1:
        if len(columns(list(unresolved)))!=2 or paid<3 or max_rank==1:
            return None,2
        x,y=list(unresolved)[:2]
        targets=[x,y,x^y]
        options={}
        active=[i for i,q in enumerate(bare.q) if q]
        forms=[1<<i for i in active]+[(1<<i)|(1<<j) for i,j in combinations(active,2)]
        for mask in forms:
            left=xor(bare.q,mask)
            if not left:continue
            bpiv=columns([quotient(piv,left&right)[0] for right in bare.q])
            for want in targets:
                gap,b=quotient(bpiv,want)
                if not gap and b:
                    subset=options.setdefault(want,[])
                    if len(subset)<8:
                        subset.append((mask,b,left&xor(bare.q,b)))
            if len(options)>=2 and all(len(v)>=2 for v in options.values()):
                accept=choose_joint(old,bare,residual,options)
                if accept is not None:
                    return accept,2
        return choose_joint(old,bare,residual,options),2
    wanted=next(iter(unresolved))
    direction=sum(1<<i for i,x in enumerate(residual) if x)
    active=[i for i,q in enumerate(bare.q) if q]
    forms=[1<<i for i in active]+[(1<<i)|(1<<j) for i,j in combinations(active,2)]
    found=0
    for a in forms:
        left=xor(bare.q,a)
        if not left:continue
        bpiv=columns([quotient(piv,left&right)[0] for right in bare.q])
        gap,b=quotient(bpiv,wanted)
        if gap or not b:continue
        h=left&xor(bare.q,b)
        adjusted=[f^h if direction>>i&1 else f for i,f in enumerate(old.q)]
        rows=affine_rows(bare.q,adjusted,bare.one)
        if not rows:continue
        inv=columns(rows+[C])
        check,new_a=quotient(inv,a)
        assert not check
        check,new_b=quotient(inv,b)
        assert not check
        twig=injection(new_a,new_b,direction)
        if twig:
            return linear_ops(rows)+twig,1
        found+=1
        if found>=limit:break
    return None,1


def phase_repair(old,bare,flags,allow):
    debt=old.sign^bare.sign
    if not debt:
        return []
    if not allow:
        return None
    controls=[((),old.one)]
    mentioned=[flag for flag in dict.fromkeys(flags) if old.bits.get(flag,0)]
    controls.extend(((b,),old.bits[b]) for b in mentioned)
    controls.extend(((a,b),old.bits[a]&old.bits[b]) for a,b in combinations(mentioned,2))
    active=[j for j,f in enumerate(old.q) if f]
    phase=[((),old.one)]+[((j,),old.q[j]) for j in active]
    phase.extend(((j,k),old.q[j]&old.q[k]) for j,k in combinations(active,2))
    generators=[]
    basis={}
    residual=debt
    code=0
    for guard,en in controls:
        for wires,h in phase:
            value=en&h
            if not value:
                continue
            put(basis,value,1<<len(generators))
            generators.append((guard,wires))
            residual,mask=quotient(basis,residual)
            code^=mask
            if not residual:
                break
        if not residual:
            break
    if residual:
        return None
    output=[]
    for i in bits(code):
        guard,wires=generators[i]
        operation=' '.join([['NEG','Z','CZ'][len(wires)],*[f'q{j}' for j in wires]])
        if len(guard)==2:
            output.extend([f'PUSH_CONDITION if {guard[0]}',operation+f' if {guard[1]}','POP_CONDITION'])
        else:
            output.append(operation+(f' if {guard[0]}' if guard else ''))
    return output


def search(program,sample,span,maximum,hmr,allow_single,max_rank):
    state=Tape(sample)
    coins={g.pos:state.coin(g.pos) for g in program if g.op=='HMR'}
    positions=[]
    census={}
    for i,g in enumerate(program):
        if g.op in ('CCX','CSWAP'):
            old,bare=state.fork(),state.fork()
            omitted=[]
            flags=[]
            deferred=0
            for stop in range(i,min(i+span,len(program))):
                op=program[stop]
                if op.op == 'Z_POW':
                    break
                if op.op=='HMR':
                    flags.append(op.other)
                    if len(flags)>hmr:break
                old.apply(op,coins,True)
                if op.op in ('CCX','CSWAP'):
                    omitted.append(stop)
                    deferred=0
                else:
                    bare.apply(op,coins,True)
                    deferred+=1
                if deferred>8 or len(omitted)>maximum:
                    break
                if len(omitted)<(1 if allow_single else 2) or old.stack!=[old.one]:
                    continue
                if not hmr and old.sign!=bare.sign:
                    continue
                recipe,rank=plan(old,bare,len(omitted),24,max_rank)
                census[str(rank)]=census.get(str(rank),0)+1
                if recipe is not None:
                    payoff=phase_repair(old,bare,flags,hmr)
                    if payoff is None:
                        continue
                    recipe+=payoff
                    new=[line for n in range(i,stop+1) if n not in omitted for line in [program[n]]]
                    work=state.fork()
                    for line in new:
                        work.apply(line,coins,True)
                    for n,text in enumerate(recipe):
                        work.apply(Gate.read(-n-1,text),coins,True)
                    assert old.q==work.q and old.sign==work.sign and old.bits==work.bits
                    paid_new=sum(row.startswith('CCX ') for row in recipe)
                    positions.append(dict(start=i,end=stop+1,omit=omitted.copy(),rank=rank,new=recipe,
                                          saved=len(omitted)-paid_new))
                    print('proposal',i,stop,len(omitted),rank,flush=True)
                    break
        state.apply(g,coins,False)
    return positions,census


def exact(program,proposals):
    if not proposals:return []
    state=Tape(0)
    coins={g.pos:state.coin(('HMR',g.pos)) for g in program if g.op=='HMR'}
    by_at={p['start']:p for p in proposals}
    accepted=[]
    for i,g in enumerate(program[:max(by_at)+1]):
        if i in by_at:
            p=by_at[i]
            old,new=state.fork(),state.fork()
            for j in range(i,p['end']):
                old.apply(program[j],coins,True)
                if j not in p['omit']:
                    new.apply(program[j],coins,True)
            for j,line in enumerate(p['new']):
                new.apply(Gate.read(-j-1,line),coins,True)
            if old.q==new.q and old.sign==new.sign and old.bits==new.bits and old.stack==new.stack:
                accepted.append(p)
        state.apply(g,coins,False)
    return accepted


def main():
    args=argparse.ArgumentParser(description=__doc__)
    args.add_argument('parent',type=Path)
    args.add_argument('output',type=Path)
    args.add_argument('--sample',type=int,default=4096)
    args.add_argument('--span',type=int,default=140)
    args.add_argument('--maximum',type=int,default=4)
    args.add_argument('--hmr',type=int,default=0)
    args.add_argument('--single',action='store_true')
    args.add_argument('--rank',type=int,choices=(1,2),default=1)
    a=args.parse_args()
    text=str(kickmix.Circuit.from_file(str(a.parent))).splitlines()
    old=text[23:]; gs=[Gate.read(i,s) for i,s in enumerate(old)]
    proposals,census=search(gs,a.sample,a.span,a.maximum,a.hmr,a.single,a.rank)
    certified=exact(gs,proposals)
    selected=[]
    reserved=set()
    for p in sorted(certified,key=lambda p:-p['saved']):
        window=set(range(p['start'],p['end']))
        if not reserved&window:
            selected.append(p)
            reserved|=window
    if selected:
        new=old.copy()
        for p in sorted(selected,key=lambda p:-p['start']):
            new[p['start']:p['end']]=[old[i] for i in range(p['start'],p['end']) if i not in p['omit']]+p['new']
        kickmix.Circuit('\n'.join(text[:23]+new)+'\n').to_file(str(a.output),format='kmb')
    report=dict(sample=a.sample,census=census,proposals=len(proposals),certified=len(certified),
                selected=selected,parent=count(str(a.parent)),candidate=count(str(a.output)) if selected else None)
    a.output.with_suffix('.json').write_text(json.dumps(report,indent=2)+'\n')
    print(report,flush=True)


if __name__=='__main__':main()
