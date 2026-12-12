"""Compile a q9 loan and a fused row-14 fanout and first carry into a full KMB."""

from argparse import ArgumentParser
from functools import lru_cache
from hashlib import sha256
from itertools import combinations
from pathlib import Path

import numpy as np

from common import prove_window, serialize, sym, tape, write_json
from csa_search import basis, lin, solve
from loan13 import END, FIRST_USE, SHA, START, loan
from rational_chart import COARSE, columns


FIRST_CARRY=11049
END_CARRY=11050
SPARES=(14,15,30)


def monomials(n, degree):
    return [sum(1<<j for j in coords) for d in range(degree+1) for coords in combinations(range(n),d)]


def quadratic_terms(affine, nonlin):
    """Strip one symplectic pivot pair from the polar matrix at each step."""
    pending=set(nonlin)
    lower=set(affine)
    gates=[]
    while pending:
        pair=min(pending)
        i=pair&-pair
        j=pair^i
        a=tuple(sorted([i, *[t^j for t in pending if t&j and t!=pair]]))
        b=tuple(sorted([j, *[t^i for t in pending if t&i and t!=pair]]))
        for x in a:
            for y in b:
                term=x|y
                where=lower if x==y else pending
                where.symmetric_difference_update([term])
        gates.append((a,b,()))
    return len(gates),tuple(sorted(lower)),tuple(gates)


@lru_cache(maxsize=60000)
def factor(terms, depth):
    """Partition an XOR into multilinear products with shared literal prefixes."""
    affine=tuple(t for t in terms if t.bit_count()<=1)
    nonlin=tuple(t for t in terms if t.bit_count()>1)
    if not nonlin:
        return 0,affine,()
    assert depth>=1 and all(t.bit_count()<=depth+1 for t in nonlin)
    # At this node a target is occupied. Factoring one literal needs a
    # clean child target only when its quotient is nonlinear or is used as
    # a factor here. A literal multiplied by an affine leaf takes one CCX.
    if all(t.bit_count() == 2 for t in nonlin):
        return quadratic_terms(affine, nonlin)
    pending=set(nonlin)
    children=[]
    cost=0
    while pending:
        options=[]
        for index in range(max(pending).bit_length()):
            lit=1<<index
            group=tuple(sorted(t for t in pending if t&lit))
            if not group:
                continue
            child=tuple(sorted(t^lit for t in group))
            subcost,subaff,subs=factor(child,depth-1)
            # A nonlinear child needs a work wire and a diagonal cleanup.
            correction=phase_cost(subaff,subs)
            score=sum(t.bit_count()-1 for t in group)-1-subcost-correction
            options.append((score,len(group),-index,lit,group,subcost,subaff,subs,correction))
        _,_,_,lit,group,subcost,subaff,subs,correction=max(options)
        children.append(((lit,),subaff,subs))
        cost+=1+subcost+correction
        pending.difference_update(group)
    return cost,affine,tuple(children)


def phase_cost(affine,children):
    # Erasing a non-affine subtree can require computing its own children.
    # A cubic sign needs only a CCZ and no target ancilla.
    return sum((0 if not sub else factor_cost(a,sub)+phase_cost(a,sub))
               for _,a,sub in children)


def factor_cost(affine,children):
    return sum(1+factor_cost(a,sub)+phase_cost(a,sub) for _,a,sub in children)


@lru_cache(maxsize=256)
def invert_monomial(monomial, change):
    mutable=monomial&change
    v=mutable
    ans=set()
    while True:
        ans.add(monomial^v)
        if not v:
            return ans
        v=(v-1)&mutable


def convert(terms, change):
    answer=set()
    for term in terms:
        answer.symmetric_difference_update(invert_monomial(term,change))
    return tuple(sorted(answer))


def rebase(terms, n, rounds):
    """Use invertible CX changes to lower the number of paid factors."""
    best=terms
    cost=factor(terms,len(SPARES)+1)[0]
    forward=[]
    for _ in range(rounds):
        good=None
        for i in range(n):
            for j in range(n):
                if i==j:
                    continue
                flag=1<<i
                new=1<<j
                coeff=set(best)
                for m in best:
                    if m&flag:
                        coeff.symmetric_difference_update([(m^flag)|new])
                proposed=tuple(sorted(coeff))
                score=factor(proposed,len(SPARES)+1)[0]
                if score<cost and (good is None or score<good[0]):
                    good=(score,i,j,proposed)
        if not good:
            break
        cost,i,j,best=good
        forward.append([j,i])
    return cost,best,forward


def sparse_fit(w, n, degree, seed):
    qs=COARSE[:n]
    w=np.unique(w & np.uint64(sum(1<<q for q in (*qs,9))))
    basis_cols=columns(w,qs)
    target=columns(w,[9])[0]
    full=(1<<len(w))-1
    ps=monomials(n,degree)
    truth=[]
    for term in ps:
        v=full
        for j,x in enumerate(basis_cols):
            if term>>j&1:
                v &= x
        truth.append(v)
    rows, null=basis(truth)
    sol=solve(rows,target)
    if sol is None:
        return None
    rng=np.random.default_rng(seed)
    def terms(c):
        return tuple(sorted(m for i,m in enumerate(ps) if c>>i&1))
    def weight(c):
        return sum(max(0,m.bit_count()-1) for i,m in enumerate(ps) if c>>i&1)
    def choose(s):
        seq=terms(s)
        return min((factor(convert(seq,g),len(SPARES)+1)[0],g,convert(seq,g)) for g in masks)
    # Start from the linear solution and descend in its nullspace using
    # monomial cost, then test shared-prefix cost on distinct local optima.
    masks=[0, (1<<n)-1, *[1<<j for j in range(n)],
           *map(int,rng.choice(1<<n,min(14,1<<n),replace=False))]
    choices={sol}
    for attempt in range(24):
        cur=sol
        if attempt and null:
            cur^=lin(null,int.from_bytes(rng.bytes((len(null)+7)//8),"little")&((1<<len(null))-1))
        while True:
            cur_weight=weight(cur)
            nearby=min((weight(cur^v),cur^v) for v in (*null,0))
            if nearby[0]>=cur_weight:
                break
            cur=nearby[1]
        choices.add(cur)
    repaired=[(*choose(s),s) for s in sorted(choices,key=weight)[:14]]
    cost,change,used,coeff=min(repaired)
    assert lin(truth,coeff)==target
    cost,used,forward=rebase(used,n,12)
    return {"wires":qs,"degree":degree,"words":len(w),"nullity":len(null),
            "logical_products":cost,"complement_bits":change,"terms":used,"basis_change":forward}


class Emitter:
    def __init__(self, physical, first_bit):
        self.physical=physical
        self.bit=first_bit
        self.rows=[]

    def prep_affine(self, terms, avoid=()):
        """Use a pivot absent from the other factor to leave it intact."""
        ids=[t.bit_length()-1 for t in terms if t]
        chosen=next(i for i in ids if (1<<i) not in avoid)
        at=self.physical[chosen]
        gates=[f"CX q{self.physical[j]} q{at}" for j in ids if j!=chosen]
        if 0 in terms:
            gates.append(f"X q{at}")
        return at,gates

    def affine(self, terms, target, phase=None):
        prefix="X" if phase is None else "NEG"
        op="CX" if phase is None else "Z"
        suffix="" if phase is None else f" if {phase}"
        for t in terms:
            if t:
                q=self.physical[t.bit_length()-1]
                self.rows.append((f"{op} q{q} q{target}" if phase is None else f"{op} q{q}")+suffix)
            else:
                self.rows.append((f"{prefix} q{target}" if phase is None else prefix)+suffix)

    def temporary(self, tree, target, available):
        a,sub=tree
        self.add(a,sub,target,available)

    def erase(self,a,sub,target,available):
        b=f"b{self.bit}"
        self.bit+=1
        self.rows.append(f"HMR q{target} {b}")
        self.phase(a,sub,[target,*available],b)

    def phase(self,a,sub,available,b):
        self.affine(a,None,b)
        for left_form,tail,children in sub:
            if children:
                target,*remain=available
                self.temporary((tail,children),target,remain)
                left,pre=self.prep_affine(left_form)
                self.rows += [*pre,f"CZ q{left} q{target} if {b}",*reversed(pre)]
                self.erase(tail,children,target,remain)
            elif tail==(0,):
                self.affine(left_form,None,b)
            else:
                left,lprep=self.prep_affine(left_form,tail)
                right,rprep=self.prep_affine(tail,left_form)
                self.rows += [*lprep,*rprep,f"CZ q{left} q{right} if {b}",
                              *reversed(rprep),*reversed(lprep)]

    def add(self,a,sub,target,available):
        self.affine(a,target)
        for left_form,tail,children in sub:
            if children:
                aux,*remaining=available
                self.temporary((tail,children),aux,remaining)
                left,pre=self.prep_affine(left_form)
                self.rows += [*pre,f"CCX q{left} q{aux} q{target}",*reversed(pre)]
                self.erase(tail,children,aux,remaining)
            elif tail==(0,):
                self.affine(left_form,target)
            else:
                left,lprep=self.prep_affine(left_form,tail)
                right,rprep=self.prep_affine(tail,left_form)
                self.rows += [*lprep,*rprep,f"CCX q{left} q{right} q{target}",
                              *reversed(rprep),*reversed(lprep)]

    def emit(self, terms,target):
        _,a,sub=factor(tuple(terms),len(SPARES)+1)
        self.add(a,sub,target,list(SPARES))
        return self.rows


def fused(parent, formula, bit):
    fanout=[int(op.split()[-1][1:]) for op in parent[FIRST_USE:11043]]
    assert fanout==[23,26,8,20,12,33,10,5,6]
    assert parent[11043:FIRST_CARRY]==["X q26","X q6","CX q6 q5","X q5","CX q6 q35","X q35"]
    assert parent[FIRST_CARRY]=="CCX q35 q5 q14"
    pivot=5
    assert pivot not in formula["wires"]
    star=[f"CX q{pivot} q{j}" for j in [9,*fanout] if j!=pivot]
    protect=[f"CX q9 q{j}" for j in formula["wires"] if j in fanout]
    emit=Emitter(formula["wires"],int(bit[1:])+1)
    gates=emit.emit(formula["terms"],pivot)
    # Complement in the original chart first, then apply the CX basis.
    negative=[f"X q{q}" for j,q in enumerate(formula["wires"]) if formula["complement_bits"]>>j&1]
    forward=[f"CX q{formula['wires'][j]} q{formula['wires'][i]}" for j,i in formula["basis_change"]]
    gates=[*negative,*forward,*gates,*reversed(forward),*reversed(negative)]
    prepare=["CX q6 q35","CX q5 q35"]
    first_product=[*prepare,"CCX q35 q6 q14",*reversed(prepare)]
    return [*star,*protect,*gates,*reversed(protect),*first_product,
            *reversed(star),f"Z q9 if {bit}",*parent[11043:FIRST_CARRY]]


def extract_words(rows):
    s=sym.State()
    s.apply(rows[:FIRST_USE])
    assert all(not v or set(v)=={frozenset()} for v in s.q)
    words=np.zeros(sym.N,dtype=np.uint64)
    for q,v in enumerate(s.q):
        m=v.get(frozenset(),0)
        bits=np.unpackbits(np.frombuffer(m.to_bytes((sym.N+7)//8,"little"),dtype=np.uint8),
                           bitorder="little")[:sym.N]
        words |= bits.astype(np.uint64)<<q
    return words


def main():
    cli=ArgumentParser(description=__doc__)
    cli.add_argument("parent",type=Path)
    cli.add_argument("out",type=Path)
    args=cli.parse_args()
    args.out.mkdir(parents=True,exist_ok=True)
    header,rows=tape(args.parent,SHA)
    words=extract_words(rows)
    candidates=[]
    for n,d in ((8,5),(9,4),(10,4),(11,4),(12,4)):
        c=sparse_fit(words,n,d,94409+n)
        if c:
            candidates.append(c)
            print(n,d,c["logical_products"],"terms",len(c["terms"]),flush=True)
    formula=min(candidates,key=lambda item:item["logical_products"])
    edit,bit,markers=loan(rows,args.parent)
    repair=fused(rows,formula,bit)
    all_edit=[*edit,*rows[END:FIRST_USE],*repair]
    proof=prove_window(rows,START,END_CARRY,all_edit)
    revised=rows[:START]+all_edit+rows[END_CARRY:]
    kmb=args.out/"q9_joint36.kmb"
    stats=serialize(header,revised,rows,kmb)
    sha=sha256(kmb.read_bytes()).hexdigest()
    repair_paid=sum(r.split()[0] in ("CCX","CCZ","CSWAP") for r in repair)-1
    assert abs(stats["mean_paid"]-(1424.9375 - 9.75 + repair_paid))<1e-12
    write_json(args.out/"q9_joint36.json",{"parent_sha256":SHA,"sha256":sha,"stats":stats,
         "proof":proof,"changed_parent_window":[START,END_CARRY],"saved_paid_before_repair":9.75,
         "repair_paid":repair_paid,"candidate_formulas":candidates,"selected":formula,"loan_markers":markers})
    (args.out/"q9_joint36.ops").write_text("\n".join(all_edit)+"\n",encoding="utf-8",newline="\n")
    print(stats,sha,repair_paid,flush=True)


if __name__=="__main__":
    main()
