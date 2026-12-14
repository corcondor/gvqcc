"""Mixed derivative cancellation on the 111 branch of b2147,b325,b331."""
import hashlib,sys,tempfile
from pathlib import Path
import kickmix as km
PARENT='f6aeed978ddf5f00d35e2b6c02e67b6210c50c4f59575268315bee81db35e3bb'
def sha(f):return hashlib.sha256(Path(f).read_bytes()).hexdigest()
def read(file):
    with tempfile.TemporaryDirectory()as tmp:
        p=Path(tmp)/'local.kmx';km.Circuit.from_file(str(file)).to_file(str(p),format='kmx')
        return p.read_text().splitlines()
def if1(b,ops):return ['PUSH_CONDITION if b%d'%b]+list(ops)+['POP_CONDITION']
def if0(b,ops):return ['BIT_INVERT b%d'%b]+if1(b,ops)+['BIT_INVERT b%d'%b]
def branch(K):
    # g1 with t=a=b331=1. Old C4 appears twice in t and b331 effects; those cancel.
    p=['Z q15','Z q1']+K[13368:13402]+K[13404:13416]+['Z q9','Z q9 if b1365']
    p+=K[13422:13436]+K[13437:13464]
    # At this instant beta=q26 and alpha=q16.  h=1+q34+q35+q7+alpha beta.
    p+=['CCX q26 q16 q23','X q23','CX q34 q23','CX q35 q23','CX q7 q23']
    p+=K[13464:13475]
    # Conjugate h to h*=h+1+q21+q9. q21 kept *without* the missing C3.
    relabel=['X q23','CX q21 q23','CX q9 q23','CX q14 q34','CX q30 q16']
    phase=[s for s in K[13019:13054] if 'q7' not in s.split() and s!='CZ q21 q23']
    phase+=['CZ q14 q26','CZ q34 q26']
    p+=relabel+phase+relabel[::-1]
    p+=K[13475:13501]
    return p
def build(src,dst):
    assert sha(src)==PARENT
    K=['']+read(src)
    assert K[12936]=='PUSH_CONDITION if b6102' and K[13312]=='POP_CONDITION'
    assert all('b6103'not in s.split() for s in K)
    guard=if1(325,if1(331,['BIT_INVERT b6103 if b2147']))
    p=guard+['BIT_INVERT b6102 if b6103']+if1(6102,K[12937:13091])+if1(6103,branch(K))
    p+=['BIT_INVERT b6102 if b6103']+if1(6102,K[13091:13312])
    ops=K[1:12936]+p+K[13313:]
    c=km.Circuit('\n'.join(ops)+'\n');c.to_file(str(dst),format='kmb')
    assert read(dst)==ops
    print('parent',sha(src),'target',sha(dst),'ops',len(c),'maxpaid',c.operation_statistics().num_toffoli_like,'depth',c.reaction_depth(),'Q',c.num_qubits,'bits',c.num_bits,'window',len(p))
if __name__=='__main__':build(*sys.argv[1:])
