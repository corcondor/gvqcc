"""Resynthesize repeated updates to one accumulator as one product.
Original InvSqrt circuit by Syed Asad Ali, see NOTICE.
"""
import itertools
import json
import sys
from pathlib import Path

import kickmix
import sym
from expected import count
from temporal_scan import Gate, Tape


def put(pivots, value, label):
    while value:
        k = value.bit_length()
        if k not in pivots:
            pivots[k] = value, label
            return
        v, l = pivots[k]
        value ^= v
        label ^= l


def quotient(pivots, value, pivot_mask=None):
    if pivot_mask is None:
        pivot_mask=sum(1 << (k-1) for k in pivots)
    label=0
    while active := value & pivot_mask:
        v,l=pivots[active.bit_length()]
        value^=v
        label^=l
    return value,label


def candidates(program):
    out = {}
    for i, a in enumerate(program):
        if a.op != 'CCX' or a.guard:
            continue
        tgt = a.wires[-1]
        count = 1
        for j in range(i+1, min(i+105, len(program))):
            g = program[j]
            if g.op == 'CCX' and g.wires[-1] == tgt and not g.guard:
                count += 1
                out.setdefault(i, []).append(j+1)
                if count == 4:
                    break
            elif g.op not in ('X','CX','SWAP','Z','CZ','CCZ','NEG','PUSH_CONDITION','POP_CONDITION') or (g.op in ('X','CX','SWAP') and tgt in g.wires):
                break
    return out


def xor_mask(q, m):
    result = 0
    while m:
        low = m & -m
        result ^= q[low.bit_length()-1]
        m ^= low
    return result


def prep_factor(mask, target):
    return [f'CX q{i} q{target}' for i in range(36) if i != target and mask >> i & 1]


def emit(a,b,e,t):
    if not a or not b or a == b:
        return None
    i = ((a & ~b) & -(a & ~b)).bit_length()-1
    if i < 0:
        a, b = b, a
        i = ((a & ~b) & -(a & ~b)).bit_length()-1
    if i < 0:
        return None
    j = ((b & ~a) & -(b & ~a)).bit_length()-1
    if j < 0:
        # b is a strict subset of a. Use a+b and b and add b back.
        a ^= b
        e ^= b
        j = (b & -b).bit_length()-1
    p = prep_factor(a,i) + prep_factor(b,j)
    return p + [f'CCX q{i} q{j} q{t}'] + p[::-1] + ([f'X q{t}'] if e >> 36 else []) + [f'CX q{i} q{t}' for i in range(36) if e >> i & 1]


def find(state, out, target, t, enable, form_masks):
    cols = tuple(i for i in range(36) if i != t)
    pivot = {}
    put(pivot, enable, 1 << 36)
    for i in cols:
        put(pivot, state.q[i] & enable, 1 << i)
    want, _ = quotient(pivot, target)
    if not want:
        return
    for a in form_masks:
        qa = xor_mask(state.q, a) & enable
        if not qa:
            continue
        sub = {}
        for i in cols:
            qi, _ = quotient(pivot, qa & state.q[i])
            put(sub, qi, 1 << i)
        gap, b = quotient(sub, want)
        if gap or not b:
            continue
        d = xor_mask(state.q, b) & qa
        residual, e = quotient(pivot, target ^ d)
        assert not residual
        yield a,b,e


def carry_snapshot(program, old_rows, tape, stop, start, coins):
    first = program[start]
    t = first.wires[-1]
    old, bare = tape.fork(), tape.fork()
    old_en = old.guard(first)
    first_first = []
    skips = set()
    for i in range(start, stop):
        g = program[i]
        old.apply(g, coins)
        if g.op != 'CCX':
            bare.apply(g, coins)
            continue
        if g.wires[-1] != t:
            return None
        skips.add(i)
        if bare.guard(g) != old_en:
            return None
        if i==start:
            first_first = [1 << j for j in g.wires[:-1]]
    if bare.stack != tape.stack:
        return None
    return old,bare,old_en,skips


def discover(program, rows, groups, n):
    state = Tape(n)
    coins = {g.pos: state.coin(g.pos) for g in program if g.op == 'HMR'}
    proposals = []
    counts = 0
    for start, g in enumerate(program):
        for stop in groups.get(start, ()):
            states=carry_snapshot(program,rows,state,stop,start,coins)
            if states is None:
                continue
            old,bare,enable,skips=states
            if old.sign != bare.sign:
                continue
            t = g.wires[-1]
            target = old.q[t] ^ bare.q[t]
            if not target or not enable:
                continue
            live = [i for i,w in enumerate(bare.q) if i != t and w & enable]
            forms = [1 << i for i in live] + [(1 << i) | (1 << j) for i,j in itertools.combinations(live,2)]
            found = []
            for a,b,e in find(bare,old,target,t,enable,forms):
                new=emit(a,b,e,t)
                if new is None:
                    continue
                found.append((new,a,b,e))
                if len(found)>=12:
                    break
            if found:
                proposals.append((start,stop,skips,found))
            counts+=1
        state.apply(g,coins,False)
    return counts,proposals


def certify(program, rows, proposals):
    state=Tape(0)
    coins={g.pos:state.coin(('coin',g.pos)) for g in program if g.op=='HMR'}
    work={}
    for a,b,s,p in proposals:
        work.setdefault(a,[]).append((b,s,p))
    chosen=[]
    end=-1
    for start,g in enumerate(program):
        if start>=end:
            for stop,skips,alts in work.get(start,[]):
                states=carry_snapshot(program,rows,state,stop,start,coins)
                if states is None:continue
                old,bare,_,_=states
                for patch,a,b,e in alts:
                    new=bare.fork()
                    new.sign=bare.sign
                    for line in patch:
                        new.apply(Gate.read(-1,line),coins)
                    if (old.q,old.bits,old.sign,old.stack,old.rotations)==(new.q,new.bits,new.sign,new.stack,new.rotations):
                        end=stop
                        chosen.append((start,stop,skips,patch))
                        break
                if end==stop:
                    break
        state.apply(g,coins,False)
    return chosen


def main():
    parent,out=map(Path,sys.argv[1:])
    rows0=str(kickmix.Circuit.from_file(str(parent))).splitlines()
    rows=rows0[23:]
    gates=[Gate.read(i,row) for i,row in enumerate(rows)]
    groups=candidates(gates)
    print('initial',sum(map(len,groups.values())),flush=True)
    counts,proposals=discover(gates,rows,groups,6144)
    print('tested',counts,'sampled',[(a,b,len(p)) for a,b,_,p in proposals],flush=True)
    chosen=certify(gates,rows,proposals) if proposals else []
    print('proved',chosen,flush=True)
    edited=rows.copy()
    for a,b,s,p in reversed(chosen):
        edited[a:b]=[rows[i] for i in range(a,b) if i not in s]+p
    c=kickmix.Circuit('\n'.join(rows0[:23]+edited)+'\n')
    c.to_file(str(out),format='kmb')
    assert str(kickmix.Circuit.from_file(str(out))).splitlines()==rows0[:23]+edited
    report=dict(parent=count(str(parent)),child=count(str(out)),tested_windows=counts,sample_feasible=len(proposals),
                exact=[[a,b,sorted(s),p] for a,b,s,p in chosen],exact_inputs=sym.N,all_measurement_histories=True)
    out.with_suffix('.json').write_text(json.dumps(report,indent=2)+'\n')
    print(report,flush=True)


if __name__=='__main__':
    main()

