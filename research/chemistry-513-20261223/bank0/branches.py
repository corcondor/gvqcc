"""Validate the first-use guards and paid accounting for every relevant history."""
import sys, json, hashlib, itertools
from pathlib import Path
from fractions import Fraction
import kickmix as km

path=Path(sys.argv[1])
cert=json.loads(Path(__file__).with_name('b1.json').read_text())
assert hashlib.sha256(path.read_bytes()).hexdigest()==cert['sha256']
c=km.Circuit.from_file(path,format='kmb')
assert c.num_bits==2 and c.num_qubits==128
ops=[op for op in str(c).splitlines() if 'REGISTER' not in op]
assert len(ops)==len(c)==82426
paid=[op for op in ops if op.split()[0] in ('CCX','CCZ','CSWAP')]
fixed=[op for op in paid if ' if ' not in op]
assert len(fixed)==230
assert len(paid)==235
# Four HMRs immediately followed by the first-use check, in circuit order.
pos=[i for i,op in enumerate(ops) if op=='PUSH_CONDITION if b1' and ops[i-1].startswith('HMR ')]
assert len(pos)==4
for i in pos:
    assert ops[i+6]=='CCX q10 q2 q126 if b0'
    assert ops[i+12:i+14]==['BIT_INVERT b1 if b0','POP_CONDITION']
total=0
for coins in itertools.product((0,1),repeat=4):
    bits=[0]*2
    active=[1]
    reloaded=0
    charged=0
    for i in range(ops.index('BIT_INVERT b1'),len(ops)):
        op,*args=ops[i].split()
        en=active[-1]
        if 'if' in args:
            en &= bits[int(args[-1][1:])]
            args=args[:-2]
        if op=='PUSH_CONDITION':active.append(en)
        elif op=='POP_CONDITION':active.pop()
        elif op=='BIT_INVERT':bits[int(args[0][1:])]^=en
        elif op=='HMR':
            if i+1 in pos:bits[0]=coins[pos.index(i+1)]
            else:bits[0]=0
        elif op=='CCX':
            assert ops[i]=='CCX q10 q2 q126 if b0'
            reloaded+=en
        elif op=='CCZ':
            assert ops[i]=='CCZ q126 q5 q4 if b0'
            charged+=en
    assert reloaded==int(any(coins)) and charged==coins[3]
    total+=reloaded+charged
assert total==23
print('PASS',len(fixed)+Fraction(total,16),'paid, 16 branch patterns')
