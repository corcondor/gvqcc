"""New five-stage partial-function chain and dirty last write for the 3d219375 KMB."""
from pathlib import Path
import hashlib,sys,tempfile
import kickmix as km
PARENT='3d219375c2986e0ac17945f7b79f2ad3c263ca7418c27709f8f3be9930685205'
def sha(f):return hashlib.sha256(Path(f).read_bytes()).hexdigest()
def read(file):
    with tempfile.TemporaryDirectory()as tmp:
        p=Path(tmp)/'local.kmx';km.Circuit.from_file(str(file)).to_file(str(p),format='kmx')
        return p.read_text().splitlines()
def if1(b,ops):return ['PUSH_CONDITION if b%d'%b]+list(ops)+['POP_CONDITION']
def around(seq,body):return seq+[body]+seq[::-1]
def branch(K):
    # I remains for first phase; h is now h+I.
    A5=['CX q12 q16','CX q1 q14','CX q34 q14','CX q35 q14']
    A4=['CX q35 q1','CX q26 q1','CX q16 q8','CX q9 q8']
    A3=['CX q16 q23','CX q34 q23']
    V3=['CX q16 q35','CX q34 q35']
    p=K[13277:13282]+['CX q7 q23']
    p+=around(A5,'CCX q16 q14 q9')
    p+=around(A4,'CCX q1 q8 q15')
    p+=around(A3+V3+['CX q15 q35'],'CCX q23 q35 q30')
    p+=['HMR q15 b1356']+if1(1356,around(A4,'CZ q1 q8'))
    # C live before G2. First read I, then write I+G2 right into q7.
    p+=K[13364:13376]
    p+=[s.replace('CCX q16 q1 q9','CCX q16 q1 q7')for s in K[13355:13364]]
    p+=[s for s in K[13376:13401]if s!='CX q9 q7']
    p+=['HMR q7 b1381','CZ q1 q18 if b1381']+K[13402:13413]
    p+=['HMR q30 b1382']+if1(1382,around(A3+V3,'CZ q23 q35')+around(A3+A4,'CCZ q23 q1 q8'))
    p+=['HMR q9 b1357']+if1(1357,around(A5,'CZ q16 q14'))
    return p
def build(src,dst):
    assert sha(src)==PARENT
    K=['']+read(src)
    assert K[13277:13477]==K[13698:13898]
    assert K[13487]==K[13909]=='HMR q23 b1767'
    p=branch(K)
    ops=K[1:13277]+p+K[13477:13488]+if1(1354,['CZ q1 q18 if b1767'])+K[13488:13698]
    ops+=p+K[13898:13910]+['CZ q1 q18 if b1767']+K[13910:]
    c=km.Circuit('\n'.join(ops)+'\n');c.to_file(str(dst),format='kmb')
    assert read(dst)==ops
    print('parent',sha(src),'target',sha(dst),'ops',len(c),'maxpaid',c.operation_statistics().num_toffoli_like,'depth',c.reaction_depth(),'Q',c.num_qubits,'bits',c.num_bits,'block',len(p))
if __name__=='__main__':build(*sys.argv[1:])

