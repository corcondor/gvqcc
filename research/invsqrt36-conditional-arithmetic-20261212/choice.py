"""Co-design of arithmetic and erasure order for the b1384 split. Original builder Syed Asad Ali."""
import sym,kickmix,json
from fast import *
from expected import count
ops0=raw[23:]
L=15690
R=15974
def guard(k,rows):
 return [f'PUSH_CONDITION if b{k}']+rows+['POP_CONDITION']
def inv(k,rows):
 return [f'BIT_INVERT b{k}']+guard(k,rows)+[f'BIT_INVERT b{k}']
def choose(old,new):
 return guard(1384,old)+inv(1384,new)
def replacement():
 p=ops0
 # b1384 known before deciding whether to keep G or H.
 z=[p[15695]]+choose(p[15690:15695],['HMR q9 b1775','CZ q23 q8 if b1775','SWAP q9 q30'])+p[15696:15707]
 z+=p[15707:15709]+['CX q9 q15 if b1384',p[15710],'CX q9 q15 if b1384']+p[15712:15716]
 old=p[15716:15728]
 # q30=P+c, q15=A, q7=0, q9=H. Compute Q=(P+y+d)(A+e+s)
 cx=['CX q14 q30','CX q11 q30','CX q14 q15','CX q8 q15']
 new=cx+['CCX q30 q15 q7']+cx[::-1]+['CX q15 q30','CX q15 q7']
 z+=choose(old,new)+p[15728:15732]
 controls=['CX q7 q30','CX q14 q30','CX q11 q30','CX q8 q2','CX q14 q2']
 z+=choose(p[15732:15750],controls+['CCX q30 q2 q15']+controls[::-1]+['CCX q11 q7 q15'])
 z+=p[15750:15753]+choose(p[15753:15762],['Z q20','Z q14','Z q9','CZ q11 q8','CZ q11 q14','CZ q20 q8','CZ q20 q24','CZ q8 q30','CZ q30 q9'])
 z+=p[15762:15764]+inv(1384,['SWAP q9 q7'])+[p[15764]]+guard(1384,p[15765:15773])+p[15773:15792]
 z+=inv(1384,['CCX q23 q8 q15 if b1388'])
 z+=p[15792:15816]+guard(1384,p[15816:15834])+p[15834:15863]
 # erase H, with G present on all branches except b1384=b1388=0.
 z+=guard(1384,p[15863:15873])
 z+=inv(1384,['HMR q30 b2137']+guard(2137,[
    'Z q20','Z q8','Z q24','CZ q20 q15 if b1388','Z q15 if b1388',
    'BIT_INVERT b1388','X q20','CCZ q23 q8 q20 if b1388','X q20','BIT_INVERT b1388']))
 z+=p[15873:15972]+guard(2135,p[15972:15974])
 return z
def write(ops,name):
 lines=raw[:23]+ops
 kickmix.Circuit('\n'.join(lines)+'\n').to_file(name,format='kmb')
 assert str(kickmix.Circuit.from_file(name)).splitlines()==lines
 print(count(name))
def prove(new):
 a=sym.State();a.apply(ops0[:L]);b=a.fork()
 a.apply(ops0[L:R],True);b.apply(new,True)
 print('diff q',[i for i in range(36)if a.q[i]!=b.q[i]])
 print('sign',[(str(k),v.bit_count())for k,v in sym.add(a.sign,b.sign).items()][:15])
 diff=[k for k in a.bits.keys()|b.bits.keys() if a.bits.get(k,{})!=b.bits.get(k,{})]
 print('classical',sorted(diff),'later',set(diff)&set(' '.join(ops0[R:]).split()))
 assert a.q==b.q and a.rot==b.rot and a.stack==b.stack and a.sign==b.sign and not set(diff)&set(' '.join(ops0[R:]).split())
 print('symbolic PASS')
if __name__=='__main__':
 z=replacement()
 prove(z)
 write(ops0[:L]+z+ops0[R:],'switch36.kmb')
