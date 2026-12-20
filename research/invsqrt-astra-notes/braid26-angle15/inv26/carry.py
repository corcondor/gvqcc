from tools26 import *
sites=[20031,20188,20343,20486,20645,20787,20940,21085,21232,21373,21525,21678,21949]
def grid(b,c):
 def t(v,e=1):return f"Z_POW q{v} "+("0.25" if e==1 else "1.75")
 def cx(a,b):return f"CX q{a} q{b}"
 a=18
 return [t(b),t(c),cx(a,b),t(b,-1),cx(b,c),t(c),cx(a,b),cx(b,c),t(c,-1),cx(a,c),cx(b,c),t(c,-1),cx(b,c)]
def row(passed=False):
 x=d.copy();out=[]
 for i,l in enumerate(x):
  if i not in sites:
   out.append(l);continue
  k=sites.index(i);a,b,c=[int(t[1:])for t in l.split()[1:]]
  assert a==18 and x[i-1]==x[i+1]=='CX q30 q18'
  assert x[i-5]==f'PUSH_CONDITION if b{2205+12*k}'
  assert x[i-6]==f'HMR q15 b{2205+12*k}'
  branch=grid(b,c)+['Z_POW q18 0.5 if b6135','BIT_INVERT b6135']
  if k<9:out+=branch
  else:
   out+=['BIT_INVERT b6136 if b6135']
   if k==9:
    for n in (2,5):out+=gate([-6135]+[2205+12*h for h in range(n)],['BIT_INVERT b6136'])
   out+=guard(-6136,[l])+guard(6136,branch)
   out+=['BIT_INVERT b6136 if b6136']
 j=out.index('PUSH_CONDITION if b2349')
 assert out[j+1]=='CZ q1 q20'
 out[j:j]=guard(6135,guard(-2349,['CX q30 q18','Z_POW q18 0.25','CX q30 q18']))
 return out
if __name__=='__main__':
 for x0 in range(8):
  q=[0]*36;q[18]=x0&1;q[1]=x0>>1&1;q[2]=x0>>2
  a=q.copy();phi=0
  for l in grid(1,2):
   op,w,v=l.split();i=int(w[1:])
   if op=='CX':q[int(v[1:])]^=q[i]
   else:phi+=int(F(v)*4)*q[i]
  assert a==q and (phi+a[18]-4*a[18]*a[1]*a[2])%8==0,(x0,a==q,phi)
 out=row();save('Carry26',out)
 p,t,n,f=e.price('Carry26.kmb',math.pi*58803291/2**64/33)
 print(p,t,n,f)
 Path('Carry26.diff').write_text('\n'.join(difflib.unified_diff(d[1:],out[1:],'R22','Carry26',lineterm='')))
