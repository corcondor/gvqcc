from pathlib import Path
import sys,hashlib
import kickmix as km
srcname,name=sys.argv[1:3]
def sha(p):return hashlib.sha256(Path(p).read_bytes()).hexdigest()
assert sha(srcname)=='22b8439f7f9051f9098863e544591e3437f1f27f87ef5dac3960a84f4af0ee68'
assert not Path(name).exists()
d=['']+str(km.Circuit.from_file(srcname)).splitlines()
def push(k,S):return [f'PUSH_CONDITION if b{k}']+S+['POP_CONDITION'] if S else []
def inv(k,j=None):return f'BIT_INVERT b{k}'+(''if j is None else f' if b{j}')
def wire(i):return f'q{i}'
def cx(i,j):return f'CX q{i} q{j}'
def trans(t,s):return [cx(x,t) for x in s]
def cc(i,j,k):return f'CCX q{i} q{j} q{k}'
def hmr(i,k):return f'HMR q{i} b{k}'
def prod(i,S,j,V,k,sign=False):
 u=trans(i,S)+trans(j,V)
 return u+[('CZ q%d q%d'%(i,j))if sign else cc(i,j,k)]+u[::-1]
def emit(t):
 return ['NEG','Z','CZ'][len(t)]+''.join(' q'+str(j)for j in t)
def cancel(ops,reg,coin):
 return [hmr(reg,coin)]+push(coin,[s if not s.startswith('CCX ')else 'CZ '+' '.join(s.split()[1:3])for s in ops])
def tau(S):return [s.replace('q14','q30')for s in S]

def mux(k,a,b):
 return ([inv(k)]+push(k,[inv(k)]+a+[inv(k)])+[inv(k)] if a else [])+push(k,b)
def conj(g,t):return g+t+g[::-1]
assert 'b1766'not in ' '.join(d).split()
g=1766
sel=[inv(325)]+push(325,[inv(331)]+push(331,[inv(g)])+[inv(331)])+[inv(325)]
TK=d[25221:25231]
assert TK[0]==hmr(14,1765)
# t=(q18+q1)(q21+q18+q27); retain only when b325=b331=0
ss=push(g,['SWAP q14 q23'])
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
recipe=sel+mux(g,TK,[])+d[25231:26389]+ss+d[26389:26471]+ss+[d[26471]]+mux(g,d[26472:26603],patch)
recipe+=[d[26603]]+push(g,TK)+d[26604:26609]+sel
yy=km.Circuit('\n'.join(d[1:25221]+recipe+d[26609:])+'\n')
yy.to_file(name,format='kmb')
zz=km.Circuit.from_file(name)
assert str(yy)==str(zz)
print(yy.reaction_depth(),yy.num_qubits,yy.num_bits,yy.operation_statistics().num_toffoli_like,len(yy),sha(name),Path(name).stat().st_size)

