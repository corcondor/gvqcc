"""Physical five-step quotient-carry patch on the measured b1354/b1380 crossover."""
import hashlib,sys,tempfile
from pathlib import Path
import kickmix as km
from itertools import permutations,product
PARENT='bcacfa395bab2aad4820b6e53634ea468fac693433bf58d4cb36c1d6a10deae4'
def sha(f):return hashlib.sha256(Path(f).read_bytes()).hexdigest()
def read(file):
    with tempfile.TemporaryDirectory()as tmp:
        p=Path(tmp)/'local.kmx';km.Circuit.from_file(str(file)).to_file(str(p),format='kmx')
        return p.read_text().splitlines()
def form(*q):return frozenset(q)
def op(g,*vs,dest=None):
    # Map k independent linear forms to physical controls by at most k shears.
    assert dest is None or all(dest not in h for h in vs)
    def search(rows,piv,ops):
        if not rows:return ops+[g+' '+(' '.join('q%d'%q for q in piv+([]if dest is None else [dest])))]+ops[::-1]
        v=rows[0]
        for q in sorted(v-set(piv)):
            w=v-{q}
            ss=search([h^w if q in h else h for h in rows[1:]],piv+[q],ops+['CX q%d q%d'%(a,q)for a in sorted(w)])
            if ss is not None:return ss
    r=search(list(vs),[],[]);assert r is not None,vs
    return r
def conj(dest,*arms):return op('CCX',*arms,dest=dest)
def pop(q,m,*arms):
    return ['HMR q%d b%d'%(q,m),'PUSH_CONDITION if b%d'%m]+op('CZ',*arms)+['POP_CONDITION']
def emit():
    # Boolean axes i,o,j,h,z,r,b,c,d,e,I,J
    wires=(1,16,18,23,34,35,12,20,8,26,7,14)
    vec=lambda mask:form(*(q for i,q in enumerate(wires)if mask>>i&1))
    i,o,j,h,z,r,b,c,d,e,I,J=map(lambda q:form(q),wires)
    l,n=form(21),form(27)
    A1,A2,A3,A4,A5=map(vec,(21,18,1050,419,65))
    L1,L2,L3,L4,L5,L6=map(vec,(1025,6,17,2729,514,2048))
    a5=(A5,L5^L6)
    a4=(A4,L4^L5^form(9))
    a3=(A3,L3^L4^form(15))
    a2=(A2,L2^L3^form(30))
    baseC=(l^j,i^j^n)
    baseI=(i,j)
    lines=['PUSH_CONDITION if b1354']
    lines+=conj(7,*baseI)
    lines+=['NEG','Z q1','Z q18','CZ q7 q27']
    lines+=conj(9,*a5)+conj(15,*a4)+conj(30,*a3)
    lines+=pop(15,1356,*a4)+pop(9,1357,*a5)
    lines+=conj(9,*a2)+conj(15,*baseC)
    lines+=op('CZ',form(15),L1)
    lines+=op('CCZ',form(15),A1,L1^L2^form(9))
    lines+=pop(15,5977,*baseC)+pop(9,1381,*a2)
    lines+=['HMR q30 b1382','PUSH_CONDITION if b1382']
    lines+=conj(9,*a5)
    lines+=op('CZ',A3,L3^L4)
    lines+=op('CCZ',A3,*a4)
    lines+=pop(9,1383,*a5)+['POP_CONDITION']
    lines+=pop(7,1766,*baseI)+['POP_CONDITION']
    return lines
def build(src,dst):
    assert sha(src)==PARENT
    K=['']+read(src);assert K[12983]=='HMR q15 b1354' and K[13333]=='HMR q9 b1380' and K[13648]=='POP_CONDITION'
    # First compute same (g=1) data without touching Y on q15.
    p=K[12986:12995]+K[13244:13334]
    # v R, R = 1 + q27 + q1*Y; then Y, swapping order causally.
    p+=['NEG if b1380','Z q27 if b1380','CZ q1 q15 if b1380','HMR q15 b1354']
    # Expose the already needed J=(q8+q35)(q20+q35) then undo affine conjugations.
    p+=K[13379:13382]+K[13379:13381][::-1]
    p+=emit()
    # q23 recorded pre-final, restore physical state and run original low-end cleanup.
    p+=K[13375:13378]+K[13379:13381]+K[13382:13398]
    # g=0 unchanged, retain original order and b5975.
    p+=K[12983:12986]+K[13398:13649]
    ops=K[1:12983]+p+K[13649:]
    out=km.Circuit('\n'.join(ops)+'\n')
    out.to_file(str(dst),format='kmb')
    assert read(dst)==ops
    print('parent',sha(src),'target',sha(dst),'ops',len(out),'maxpaid',out.operation_statistics().num_toffoli_like,'depth',out.reaction_depth(),'Q',out.num_qubits,'bits',out.num_bits,'newlen',len(p))
if __name__=='__main__':build(*sys.argv[1:])
