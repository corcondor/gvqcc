# SPDX-License-Identifier: Apache-2.0
# Original circuit builder Syed Asad Ali; preserve inherited NOTICE and LICENSE.
# Research only: exact complete #608 source; fixed physical two-block witness.
import sys, collections, json
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'r3262_maoxin36'))
from build_deferred import read, write, sha
PARENT='85fbda03a5b4eb56ee4bf1f918211f9b8f04538b804757d5c6c00bdc44bf6ce3'
CHILD='bccf09dd13c300442782bde6abae7490d4e069fcb964f95a73a98b65f9e129e2'

def compile_block(old, data, bit, second):
    A,B,C,D,E,F,S,T=data
    angles=[r[4] for r in old if r[0]&127==19]
    assert len(angles)==len(set(angles))==6
    out=[]
    def emit(k,*w,m=None,c=None,angle=None):
        out.append((k|(128 if c is not None else 0),tuple(w),m,c,angle))
    def cx(a,b):emit(33,a,b)
    def ccx(a,b,c):emit(49,a,b,c)
    def x(a):emit(17,a)
    def rot(i,w):emit(19,w,angle=angles[i])
    def prep(q,ws):
        for w in ws:cx(w,q)
    def undo(q,ws):
        for w in reversed(ws):cx(w,q)
    if not second:x(E)
    rot(0,E)
    if not second:x(E)
    # Hold one common bilinear product through the entire phase sequence.
    prep(A,[B,C,E]);ccx(A,S,18);undo(A,[B,C,E])
    x(19);cx(A,19)
    if second:cx(T,19)
    prep(A,[E]);ccx(A,T,19);undo(A,[E]);rot(1,19)
    cx(18,19);cx(A,19);cx(D,19)
    if second:cx(T,19)
    prep(A,[C,D,E]);cx(T,S);ccx(A,S,19);cx(T,S);undo(A,[C,D,E]);rot(5,19)
    cx(18,19);cx(B,19);cx(D,19)
    if second:cx(S,19)
    prep(A,[B,C,D]);cx(T,S);ccx(A,S,19);cx(T,S);undo(A,[B,C,D]);rot(3,19)
    cx(18,19);cx(B,19);cx(C,19)
    if second:cx(S,19)
    prep(A,[C]);ccx(A,T,19);undo(A,[C]);rot(2,19)
    cx(C,19);cx(F,19)
    prep(A,[F]);ccx(A,S,19);undo(A,[F])
    prep(B,[C,D,F]);ccx(B,T,19);undo(B,[C,D,F]);rot(4,19)
    # Repay final accumulator debt from original data coordinates.
    emit(80,19,m=bit);emit(0,c=bit);emit(16,F,c=bit)
    cx(F,C);emit(32,C,S,c=bit);cx(F,C)
    cx(F,D);emit(32,D,T,c=bit);cx(F,D)
    # Repay the common product once, not after each use.
    emit(80,18,m=bit+1)
    prep(A,[B,C,E]);emit(32,A,S,c=bit+1);undo(A,[B,C,E])
    if second:x(E)
    return out

def cert(old,new,j):
    """Generate exact Bool SSA equality theorem for the concrete physical gates.
       Every touched data bit and each old/new HMR coin is universally quantified.
       Entry q18,q19=0; classical HMR destinations proved private by whole-tape audit.
       Rotations compared by their unchanged, distinct angle identifiers within each block.
    """
    data=sorted({i for r in old+new for i in r[1]}-{18,19})
    angles=[r[4] for r in old if r[0]&127==19]
    args=['q'+str(i) for i in data];lets=[]
    def build(rows,tag):
        q={i:'q'+str(i) for i in data};q[18]=q[19]='false';phase='false';rot={};b={}
        def assign(expr):
            name=tag+str(len(lets));lets.append((name,expr));return name
        for o,w,m,c,a in rows:
            k=o&127;g='true' if c is None else b[c]
            if k in (17,33,49):
                assert c is None
                t=w[-1];p=' && '.join(q[i] for i in w[:-1]) or 'true'
                q[t]=assign(f'Bool.xor {q[t]} ({p})')
            elif k==80:
                assert c is None
                coin=tag+'coin'+str(m);args.append(coin);b[m]=coin
                phase=assign(f'Bool.xor {phase} ({coin} && {q[w[0]]})')
                q[w[0]]='false'
            elif k in (0,16,32):
                p=' && '.join([g]+[q[i] for i in w]);phase=assign(f'Bool.xor {phase} ({p})')
            elif k==19:
                assert c is None and angles.index(a) not in rot;rot[angles.index(a)]=q[w[0]]
            else:raise ValueError(o)
        return [q[i] for i in sorted(q)]+[phase]+[rot[i] for i in range(6)]
    a,b=build(old,'u'),build(new,'v')
    assert len(a)==len(b)
    return (f'theorem block{j} ({" ".join(args)} : Bool) :\n'
            +''.join(f'  let {n} := {expr}\n' for n,expr in lets)
            +'  '+' ∧\n  '.join(f'({x} = {y})' for x,y in zip(a,b))
            +' := by\n  bv_decide\n\n'+f'#print axioms block{j}\n')

def main():
    raw=Path(sys.argv[1]).read_bytes();assert sha(raw)==PARENT
    h,regs,rows=read(raw);assert h[2]==36 and len(rows)==35340
    patches=[];proofs=[]
    for j,(lo,hi,data,bit,second) in enumerate([
        (10604,10682,[3,7,11,26,31,34,20,28],2233,False),
        (10864,10941,[2,6,10,14,25,35,20,28],6393,True)]):
        old=rows[lo:hi];new=compile_block(old,data,bit,second)
        hm=[r[2] for r in old if r[0]==80]
        for m in hm:
            assert all(lo<=i<hi for i,r in enumerate(rows) if r[2]==m or r[3]==m)
        assert all(r[2] not in (bit,bit+1) and r[3] not in (bit,bit+1) for r in rows)
        patches.append((lo,hi,new));proofs.append(cert(old,new,j))
    rr=rows[:]
    for lo,hi,new in reversed(patches):rr[lo:hi]=new
    d=write(h,regs,rr);assert sha(d)==CHILD,sha(d);assert read(d)[2]==rr
    Path('phase_fused.kmb').write_bytes(d)
    Path('Concrete.lean').write_text('import Std.Tactic.BVDecide\nset_option maxRecDepth 10000\nset_option maxHeartbeats 0\nnamespace Fusion\n'+''.join(proofs)+'\nend Fusion\n')
    count=lambda r:collections.Counter(o&127 for o,*_ in r)
    a,b=count(rows),count(rr)
    print(json.dumps(dict(parent=PARENT,child=CHILD,width=36,ops=[len(rows),len(rr)],static_paid=[sum(a[k] for k in (48,49,50)),sum(b[k] for k in (48,49,50))],HMR=[a[80],b[80]],local_proof_scope='arbitrary touched data and all independent HMR coins, initially clean q18 and q19; exact six angle predicates per block'),indent=2))
if __name__=='__main__':main()
