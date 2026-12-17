"""D1016: apply just the InvSqrt36 research delta to a local R3 KMB.
Usage: python recipe1016.py R3.kmb D1016.kmb (KickMix 1.0.0).
No parent bytes, private R3 arithmetic or external data are embedded here.
The terminal product identity is from the published D1006/recipe1006.py.
"""
from pathlib import Path
import sys,hashlib
import kickmix as km
srcname,name=sys.argv[1:3]
def sha(p):return hashlib.sha256(Path(p).read_bytes()).hexdigest()
assert sha(srcname)=='28b14145927fdd77c24435b2ff4300ebfcb6936e49d8b58badffcc0da1648c99'
if Path(name).exists(): raise FileExistsError(name)
if not __debug__: raise RuntimeError('Use Python without -O')
d=['']+str(km.Circuit.from_file(srcname)).splitlines()
def push(k,S):return [f'PUSH_CONDITION if b{k}']+S+['POP_CONDITION'] if S else []
def inv(k,j=None):return f'BIT_INVERT b{k}'+(''if j is None else f' if b{j}')
def cx(i,j):return f'CX q{i} q{j}'
def trans(t,s):return [cx(x,t) for x in s]
def cc(i,j,k):return f'CCX q{i} q{j} q{k}'
def hmr(i,k):return f'HMR q{i} b{k}'
def prod(i,S,j,V,k,sign=False):
 u=trans(i,S)+trans(j,V)
 return u+[('CZ q%d q%d'%(i,j))if sign else cc(i,j,k)]+u[::-1]
def cancel(ops,reg,coin):
 return [hmr(reg,coin)]+push(coin,[s if not s.startswith('CCX ')else 'CZ '+' '.join(s.split()[1:3])for s in ops])
def conj(g,t):return g+t+g[::-1]
TK=d[25221:25231]
assert TK[0]==hmr(14,1765)
assert d[25683]=='PUSH_CONDITION if b6104' and d[25685]==inv(6102)
assert d[26268]=='PUSH_CONDITION if b6101' and d[26271]==cc(21,26,14)
assert d[26323]==hmr(23,1365) and d[26396]==hmr(23,1365)+' if b331'
assert d[26389]==cc(16,8,14) and d[26471]=='PUSH_CONDITION if b1354'
assert d[26472]==cc(1,18,7) and d[26482]==cx(7,23)
# Qbar=Q0+1+a+c+x20+R0, Rbar starts R0
patch=d[26477:26482]+['X q23']+trans(23,[16,21,20,9])+d[26483:26503]
# W low-dimensional phase
p=prod(21,[27],1,[27],30)
q=prod(16,[21,1],34,[14,21,1,30],7)
patch+=q+['CZ q7 q30','CZ q7 q16']
assert d[26560]==hmr(30,1382)
patch+=d[26560:26566]
patch+=p+['NEG','Z q34','Z q18','Z q1','CZ q1 q34','CZ q27 q18','CZ q14 q21','CZ q14 q18']
patch+=['CZ q30 q34','CZ q30 q21','CZ q30 q18']
patch+=conj(trans(30,[34,1,27])+trans(7,[34,27])+trans(34,[14]),['CCZ q30 q7 q34'])
patch+=cancel(p,30,5977)
# q7 measured when q30 now free; replace Dbar via paid triple if b1381=1
patch+=[hmr(7,1381)]+push(1381,prod(16,[21,1],34,[14,21,1],7,True)+conj(trans(16,[21,1])+['X q35'],['CCZ q16 q15 q35']))
assert d[26566]==hmr(15,1356) and d[26601]=='CZ q1 q18'
patch+=d[26566:26601]+['NEG','Z q16','Z q21','Z q20']+conj([cx(35,8),cx(35,20)],['CZ q8 q20'])+['POP_CONDITION']
assert d[26603]=='POP_CONDITION' and d[26608]=='POP_CONDITION'
# Bring the classical guard to the beginning. The two b6104 toggles
# must remain scoped, but the b6104 quantum phase is still paid later.
cond=d[25661:25686]+['POP_CONDITION']
recipe=cond+[inv(6101)]+push(6101,TK)+[inv(6101)]
recipe+=d[25231:25661]+[d[25683]]+d[25686:26269]
# K = J+(c+J)v.  K+(e+K)(z+K) = ez + J(e+z) + (c+J)v(e+z).
recipe+=push(331,[inv(1324,330),inv(1326),'CZ q18 q23','CX q18 q23',
                  'CZ q9 q23','CX q9 q21','CCZ q21 q26 q23','CX q9 q21','CX q18 q23'])
# Use q23 after its real measurement; preserve b1327 on its original guard.
recipe+=[d[26323],hmr(23,1327)+' if b331']+d[26324:26357]+d[26359:26376]
recipe+=['Z q9 if b1365']+d[26382:26389]
recipe+=['SWAP q14 q23']+d[26389:26396]+d[26397:26471]+['SWAP q14 q23']
recipe+=[d[26471]]+patch+['POP_CONDITION']+TK+d[26604:26609]
yy=km.Circuit('\n'.join(d[1:25221]+recipe+d[26609:])+'\n')
yy.to_file(name,format='kmb')
assert str(yy)==str(km.Circuit.from_file(name))
assert sha(name)=='67bf52b345510a74030fd2fdf22604411bd5c1e6113e51c913b9e0ce1dab3b7f'
print(sha(name),Path(name).stat().st_size,yy.num_qubits,yy.num_bits,
      yy.reaction_depth(),len(yy),yy.operation_statistics().num_toffoli_like)
