from shrink import *
def direct(src,new=False):
 # Replace compute-phase-HMR masks with the same conditional cubic phase.
 f=src.copy()
 for i in ([24137] if new else [23936,24137]):
  a,b,t=ops[i][1];k=ops[i][3];y=next(x for x in ops[i+1][1]if x!=t)
  assert f[i-1:i+5]==[f'CCX q{a} q{b} q{t} if b{k}',raw[i],f'PUSH_CONDITION if b{k}',f'HMR q{t} b{k+1}',f'CZ q{a} q{b} if b{k+1}','POP_CONDITION']
  assert ops[i+1][0]=='CZ' and ops[i+1][3]==k and ops[i+1][1] in ([t,y],[y,t])
  f[i-1:i+5]=[f'CCZ q{a} q{b} q{y} if b{k}']+['']*5
 for r in range(9):
  i=34801+11*r;a,b,t=ops[i][1];y=ops[i+1][1][0];k=1619+r;m=2115+r
  assert f[i-1:i+5]==[f'CCX q{a} q{b} q35 if b{k}',f'CZ q{y} q35',f'HMR q35 b{m}',f'PUSH_CONDITION if b{k}',f'CZ q{a} q{b} if b{m}','POP_CONDITION']
  f[i-1:i+5]=[f'CCZ q{a} q{b} q{y} if b{k}']+['']*5
 for k in ([1404] if new else [1386,1404])+list(range(2115,2124)):
  assert not any(x.endswith(' b'+str(k)) for x in f)
 if new:
  from patch import patch
  f=patch(f)
 return list(filter(None,f))
