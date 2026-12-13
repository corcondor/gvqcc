"""Exact classical support of every paid update, obtained by eliminating x."""
import argparse
import json
from functools import reduce
from operator import xor
from pathlib import Path

import kickmix
import sym
from expected import count
from inv_guard import BDD
from merge_accumulator import put
from temporal_scan import Gate,Tape


def independent_inputs(poly):
    """Row pivots of the x-by-monomial coefficient matrix."""
    cols={}
    for mask in poly.values():
        put(cols,mask,0)
    return [i-1 for i in cols]


def coefficients_on(poly,rows):
    return [tuple(m for m,v in poly.items() if (v>>row)&1) for row in rows]


def causal_world(ops):
    bdd=BDD()
    variables={g.pos:bdd.fresh() for g in ops if g.op=='HMR'}
    return bdd,variables


def effect(t,g):
    w=g.wires
    q=t.q
    if g.op=='CCZ':
        return sym.mul(sym.mul(q[w[0]],q[w[1]]),q[w[2]])
    if g.op=='CSWAP':
        return sym.mul(q[w[0]],sym.add(q[w[1]],q[w[2]]))
    return sym.mul(q[w[0]],q[w[1]])


def fit(bdd,variables,ops):
    t=Tape(0)
    coins={g.pos:t.coin(g.pos) for g in ops if g.op=='HMR'}
    monomials={frozenset():1}

    def convert(forms):
        out=0
        for m in forms:
            if m not in monomials:
                monomials[m]=reduce(bdd.AND,(variables[pos] for pos in sorted(m)),1)
            out=bdd.XOR(out,monomials[m])
        return out

    selected={}
    tried=0
    rank_hist={}
    for g in ops:
        if g.op in ('CCX','CCZ','CSWAP'):
            guard=t.guard(g)
            if guard:
                assert all(x==sym.ALL for x in guard.values())
                old=convert(guard.keys())
                polynomial=sym.mul(guard,effect(t,g))
                rows=independent_inputs(polynomial)
                rank_hist[len(rows)]=rank_hist.get(len(rows),0)+1
                supports=coefficients_on(polynomial,rows)
                predicate=reduce(bdd.OR,map(convert,supports),0)
                assert bdd.AND(predicate,bdd.NOT(old))==0
                if bdd.prob(predicate)<bdd.prob(old):
                    selected[g.pos]=(predicate,bdd.prob(old),bdd.prob(predicate),len(rows))
                    print('support',g.pos,g.op,selected[g.pos],flush=True)
            tried+=1
        t.apply(g,coins,False)
    return selected,tried,rank_hist


def lift(bdd,variables,ops,text,selected):
    by_variable={bdd.nodes[v][0]:pos for pos,v in variables.items()}
    outputs={}
    events={}
    next_id=25000

    def fresh():
        nonlocal next_id
        name=f'b{next_id}'
        next_id+=1
        return name

    def coin(variable):
        if variable not in events:
            saved=fresh()
            negated=fresh()
            pos=by_variable[variable]
            gate=ops[pos]
            # A disabled HMR would otherwise expose its previous output bit.
            # Copy the coin only when the operation actually ran.
            rows=[f'BIT_INVERT {saved} if {gate.other}']
            if gate.guard:
                rows=[f'PUSH_CONDITION if {gate.guard}']+rows+['POP_CONDITION']
            # Complement is generated when consumed, outside any source stack.
            events[variable]=(pos,saved,negated,rows)
        return events[variable][1:3]

    def arm(built,signal,test):
        if not signal:
            return []
        if signal==1:
            return [f'BIT_INVERT {built} if {test}']
        return [f'PUSH_CONDITION if {test}',f'BIT_INVERT {built} if {signal}','POP_CONDITION']

    # Generate each recipe at the target itself, where all referenced old
    # measurement branches already exist. The helper flags belong only to it.
    for idx,(predicate,*_) in selected.items():
        stack=[]
        names={0:0,1:1}
        used_variables=set()

        def node(k):
            if k in names:
                return names[k]
            v,lo,hi=bdd.nodes[k]
            a,b=node(lo),node(hi)
            source,flipped=coin(v)
            used_variables.add(v)
            result=fresh()
            # A complement must be fresh per recipe because different
            # target guards can enable these computations differently.
            flipped=fresh()
            stack.extend([f'BIT_INVERT {flipped}',f'BIT_INVERT {flipped} if {source}'])
            stack.extend(arm(result,a,flipped)+arm(result,b,source))
            names[k]=result
            return result

        signal=node(predicate)
        assert all(events[v][0]<idx for v in used_variables)
        if signal:
            op=text[idx].partition(' if ')[0]
            outputs[idx]=stack+[op+(f' if {signal}' if signal!=1 else '')]
        else:
            outputs[idx]=[]
    inserts={pos:lines for pos,_,_,lines in events.values()}
    return [item for i,row in enumerate(text) for item in outputs.get(i,[row])+inserts.get(i,[])]


def main():
    args=argparse.ArgumentParser(description=__doc__)
    args.add_argument('parent',type=Path)
    args.add_argument('output',type=Path)
    a=args.parse_args()
    text=str(kickmix.Circuit.from_file(str(a.parent))).splitlines()
    rows=text[23:];gs=[Gate.read(i,line) for i,line in enumerate(rows)]
    bdd,variables=causal_world(gs)
    selected,trials,rank_hist=fit(bdd,variables,gs)
    root=count(str(a.parent))
    delta=sum(old-new for _,old,new,_ in selected.values())
    if selected:
        new=lift(bdd,variables,gs,rows,selected)
        kickmix.Circuit('\n'.join(text[:23]+new)+'\n').to_file(str(a.output),format='kmb')
        candidate=count(str(a.output))
        assert abs(root['mean_paid']-candidate['mean_paid']-delta)<1e-9
    else:
        candidate=None
    report=dict(trials=trials,measurements=len(variables),coefficient_rank_histogram=rank_hist,
                selected=selected,paid_saving=delta,parent=root,candidate=candidate)
    a.output.with_suffix('.json').write_text(json.dumps(report,indent=2)+'\n')
    print(report,flush=True)


if __name__=='__main__':main()
