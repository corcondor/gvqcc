"""Recompute the complete distribution of paid costs.
Usage: python -B proofs/audit.py extracted_submission
"""
import sys, json, os, collections, hashlib
from fractions import Fraction
from pathlib import Path
root=Path(__file__).resolve().parent.parent
folder=Path(sys.argv[1]).resolve()
os.environ['ANGLE_PARENT']=str(folder)
sys.path[:0]=[str(root/'bank0S'),str(root/'validation')]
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
        main[k]=dict(histogram=dict(hist),hmr_paid_indices=variables)
    total=sum(distribution.values())
    mean=Fraction(sum(x*w for x,w in distribution.items()),total)
    assert mean==Fraction(result['angles_toffoli_per_pass'])
    print(json.dumps(dict(paid=str(mean),min=min(distribution),max=max(distribution),
                      probabilities={k:str(Fraction(w,total))for k,w in sorted(distribution.items())},
                      banks=main),indent=2))
if __name__=='__main__':audit()
