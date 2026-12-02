# SPDX-License-Identifier: Apache-2.0
# Original circuit builder Syed Asad Ali. Retain inherited NOTICE/LICENSE.
# Fixed witness of joint affine-frame synthesis. Research only.
import sys,collections,json
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'r3262_maoxin36'))
from build_deferred import read,write,sha
PARENT='bccf09dd13c300442782bde6abae7490d4e069fcb964f95a73a98b65f9e129e2'
CHILD='37fc5e030f641ef49d227788fca77925dbeed7d897c057f3d3a5aac6f6817483'
PATCHES=[(10604,10683,'''17 31 - - -
19 31 - - 0
33 7,3 - - -
33 11,3 - - -
33 26,3 - - -
49 3,28,18 - - -
33 7,3 - - -
33 11,3 - - -
33 26,3 - - -
33 31,3 - - -
17 3 - - -
49 3,28,19 - - -
33 19,3 - - -
33 31,3 - - -
19 3 - - 1
33 31,7 - - -
17 7 - - -
33 28,20 - - -
33 19,3 - - -
49 7,20,19 - - -
33 19,7 - - -
33 31,7 - - -
19 7 - - 3
33 28,20 - - -
33 31,26 - - -
17 26 - - -
33 19,7 - - -
49 20,26,19 - - -
33 18,26 - - -
33 19,26 - - -
33 31,26 - - -
19 26 - - 2
33 7,26 - - -
33 11,26 - - -
33 18,26 - - -
33 19,26 - - -
33 34,26 - - -
49 26,20,19 - - -
33 34,11 - - -
49 11,28,19 - - -
33 18,19 - - -
33 34,19 - - -
17 19 - - -
19 19 - - 5
33 34,3 - - -
17 3 - - -
33 28,20 - - -
49 3,20,19 - - -
33 11,19 - - -
33 18,19 - - -
19 19 - - 4
80 19 6395 - -
128 - - 6395 -
33 34,11 - - -
144 11 - 6395 -
33 11,3 - - -
33 34,3 - - -
33 28,20 - - -
160 3,20 - 6395 -
33 11,7 - - -
17 7 - - -
160 7,28 - 6395 -
80 18 6396 - -
33 3,26 - - -
33 11,26 - - -
33 34,26 - - -
160 26,28 - 6396 -
33 11,3 - - -
33 11,7 - - -
33 3,26 - - -
33 7,26 - - -
33 11,26 - - -
17 31 - - -'''),(10865,10947,'''19 25 - - 0
33 10,2 - - -
49 2,28,18 - - -
33 10,2 - - -
33 25,2 - - -
49 2,28,19 - - -
33 2,19 - - -
33 25,19 - - -
33 28,19 - - -
17 19 - - -
19 19 - - 1
33 25,6 - - -
33 28,20 - - -
49 6,20,19 - - -
33 2,19 - - -
33 6,19 - - -
33 20,19 - - -
19 19 - - 3
33 2,6 - - -
33 10,6 - - -
33 25,6 - - -
33 28,20 - - -
49 6,20,19 - - -
33 2,19 - - -
33 6,19 - - -
33 18,19 - - -
33 20,19 - - -
19 19 - - 4
33 14,6 - - -
33 25,6 - - -
33 28,20 - - -
49 6,20,19 - - -
33 10,19 - - -
33 14,19 - - -
33 18,19 - - -
19 19 - - 2
33 2,6 - - -
33 25,6 - - -
33 35,6 - - -
33 28,20 - - -
49 6,20,19 - - -
33 35,10 - - -
49 10,28,19 - - -
33 14,19 - - -
33 35,19 - - -
19 19 - - 5
80 19 6397 - -
128 - - 6397 -
144 35 - 6397 -
160 10,20 - 6397 -
33 35,14 - - -
160 14,28 - 6397 -
80 18 6398 - -
33 2,10 - - -
33 25,10 - - -
33 35,10 - - -
160 10,28 - 6398 -
33 25,2 - - -
33 2,6 - - -
33 10,6 - - -
33 14,6 - - -
33 2,10 - - -
33 35,14 - - -
17 25 - - -''')]
def decode(s,old):
    angles=[r[4] for r in old if r[0]&127==19]
    out=[]
    for line in s.splitlines():
        o,w,b,g,a=line.split()
        out.append((int(o),tuple(map(int,w.split(','))) if w!='-' else (),int(b) if b!='-' else None,int(g) if g!='-' else None,angles[int(a)] if a!='-' else None))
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
    h,regs,rows=read(raw);assert h[2:4]==[36,6395] and len(rows)==35346
    pp=[];proofs=[]
    for j,(lo,hi,s) in enumerate(PATCHES):
        old=rows[lo:hi];new=decode(s,old)
        for m in [r[2] for r in old if r[0]==80]:
            assert all(lo<=i<hi for i,r in enumerate(rows) if r[2]==m or r[3]==m)
        assert all(r[2] not in range(6395,6399) and r[3] not in range(6395,6399) for r in rows)
        pp.append((lo,hi,new));proofs.append(cert(old,new,j))
    rr=rows[:]
    for lo,hi,new in reversed(pp):rr[lo:hi]=new
    h[3]=6399
    d=write(h,regs,rr);assert sha(d)==CHILD,sha(d);assert read(d)[2]==rr
    Path('joint_frame.kmb').write_bytes(d)
    Path('Concrete.lean').write_text('import Std.Tactic.BVDecide\nset_option maxRecDepth 10000\nset_option maxHeartbeats 0\nnamespace JointFrame\n'+''.join(proofs)+'\nend JointFrame\n')
    counts=lambda r:dict(collections.Counter(o&127 for o,*_ in r))
    print(json.dumps(dict(parent=PARENT,child=CHILD,width=36,ops=[len(rows),len(rr)],counts=[counts(rows),counts(rr)],expected_paid=1435,official=False),indent=2))
if __name__=='__main__':main()
