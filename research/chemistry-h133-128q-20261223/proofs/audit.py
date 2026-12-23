"""Recompute high-space dimensions and the complete distribution of paid costs.
Usage: python -B proofs/audit.py extracted_submission
"""
import sys, json, os, collections, hashlib
from fractions import Fraction
from pathlib import Path
root=Path(__file__).resolve().parent.parent
folder=Path(sys.argv[1]).resolve()
os.environ['ANGLE_PARENT']=str(folder)
sys.path[:0]=[str(root/'bank0'),str(root/'validation')]
from inner import apply,rank,bs,red,add,XX,ids
import kickmix as km
from exact import ONE,M,times,plus,prob
def counts(path):
    # Classical HMR outcomes are unconstrained Boolean variables. Only those
    # reaching a paid instruction need direct enumeration.
    C=km.Circuit.from_file(str(path))
    h=0
    B=[{} for i in range(C.num_bits)]
    guards=[]
    stack=[ONE]
    for line in str(C).splitlines():
        op,*args=line.split()
        enable=stack[-1]
        if 'if' in args:
            enable=times(enable,B[int(args[-1][1:])])
            args=args[:-2]
        if op=='PUSH_CONDITION':stack.append(enable)
        elif op=='POP_CONDITION':stack.pop()
        elif op in ('CCX','CCZ','CSWAP'):guards.append(enable)
        elif op=='HMR':
            j=int(args[1][1:])
            B[j]=plus(B[j],times(enable,plus(B[j],{1<<h:M})))
            h+=1
        elif op=='BIT_INVERT':
            j=int(args[0][1:])
            B[j]=plus(B[j],enable)
        elif op.startswith('BIT_'):raise ValueError(op)
    assert len(stack)==1
    union=0
    for g in guards:
        for k,z in g.items():
            assert z==M
            union|=k
    assert union.bit_count()<=12
    hist=collections.Counter()
    i=union
    while True:
        hist[sum(sum(int(i&k==k)for k in g)%2 for g in guards)]+=1
        if not i:break
        i=(i-1)&union
    mean=Fraction(sum(t*n for t,n in hist.items()),1<<union.bit_count())
    assert mean==sum(map(prob,guards))
    return hist,mean,list(ids(union))
def spaces(file):
    d=json.loads(file.read_text())
    F=d['fix14_199'];U=d['U81_199'];pre=d['first_gates']
    nr=d['nr'];f=d['n_f8'];full=(1<<f)-1
    assert U[:14]==F and len(d['U144_gates'])==len(U)-14
    hist=collections.Counter(map(len,d['rows']))
    assert sum(i*j for i,j in hist.items())==1219
    assert sorted(a for r in d['rows']for a in r.values())==list(range(1219))
    C=[d[v][i]for i in pre for v in ('hu_199','hv_199')]+d['partial_controls']
    P=[d[k+'_199']for k in ('p1','p2','p3')]
    rows=[]
    for n in range(14,len(U)+1):
        if n>14:
            a,b,_=d['U144_gates'][n-15]
            assert apply(U[:n-1],a)&apply(U[:n-1],b)==U[n-1]
        t=rank(C+U[:n])
        rows.append([n,t,rank(C)+n-t])
    Ts=rank(U+C)
    assert rank(U)==len(U) and rank(U+C+P)==Ts+3
    H=bs(d['H_199'])
    assert len(H)==d['dimH'] and all(not red(H,x)[0] for x in U+C+P)
    X=bs(U+P)
    for a,b in d['stage3']:
        assert not red(X,a)[0] and not red(X,b)[0] and add(X,a&b)[0]
    assert len(X)==Ts+3 and all(not red(X,c)[0]for c in C)
    for a,b in d['stream']:
        assert not red(X,a)[0] and not red(X,b)[0] and add(X,a&b)[0]
    assert len(X)==len(H) and all(not red(X,v)[0] for v in d['H_199'])
    # Compute 30 x 7 independent-column incidence vectors over the output space.
    cols=[sum(p<<(7*j)for j in ids(t)) for a,b,t in d['gates'] for p in (a,b)]
    assert rank(cols)==188
    E=[XX(v for v,(a,b,t) in zip(d['hu_199'],d['gates'])if b&1 and t>>i&1)for i in range(30)]
    link_rank=rank([v&full for v in U+d.get("vchain",[])+E]) if 'vchain' in d else None
    # Quotient by the three split coordinates; bank 7 uses two P-dependent products first.
    W=U+[a&b for a,b in d["stage3"][:2 if d["bank"]==7 else 0]]
    assert rank(P)==3 and rank(P+W+C)==Ts+3
    eff=rank(P+C)+rank(P+W)-rank(P+W+C)-3
    assert rank(P+W)==69 and rank(P+C)==rank(C)+3
    return dict(effective_U_mod_P=rank(P+W)-3,effective_common_mod_P=eff,fibers=dict(hist),high=len(H),mixed_rank=rank(cols),n_first=len(pre),
                control_count=len(C),control_rank=rank(C),dim_U=len(U),T_before_split=Ts,
                T_with_split=Ts+3,cut_start=len(U)+3,stage3=len(d['stage3']),stream=len(d['stream']),
                common=rank(C)+len(U)-Ts,rank_U_chain_E1_full_rows=link_rank,
                rows_U_T_intersection=rows)
def audit():
    result=json.loads((root/'results/exact.json').read_text())
    distribution={0:1}
    main={}
    for k,row in enumerate(result['banks']):
        p=folder/f'angle_k_{k}.kmb'
        assert hashlib.sha256(p.read_bytes()).hexdigest()==row['sha256']
        hist,m,variables=counts(p)
        assert m==Fraction(row['paid'])
        nxt=collections.Counter()
        for x,f in distribution.items():
            for y,g in hist.items():nxt[x+y]+=f*g
        distribution=nxt
        if k in (0,1,5,7,11):
            f=root/('solver/certs' if k else 'bank0')/f'angle_k_{k}.json'
            main[k]=dict(**spaces(f),histogram=dict(hist),hmr_paid_indices=variables)
    total=sum(distribution.values())
    mean=Fraction(sum(x*w for x,w in distribution.items()),total)
    assert mean==Fraction(result['angles_toffoli_per_pass'])
    print(json.dumps(dict(paid=str(mean),min=min(distribution),max=max(distribution),
                      probabilities={k:str(Fraction(w,total))for k,w in sorted(distribution.items())},
                      banks=main),indent=2))
if __name__=='__main__':audit()
