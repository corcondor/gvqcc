from cols import *
import json
def synth(B,f):
 n=len(B)
 for m in range(2,1<<(n-1),2):
  a=ev(m,B)
  if solve(reduction([x&a for x in B])[0],f&a)==None:continue
  r=solve(reduction(B+[x&a for x in B])[0],f)
  if r==None:continue
  b=r>>n;c=r&((1<<n)-1)
  assert ev(c,B)^(ev(m,B)&ev(b,B))==f
  B.append(f)
  return [m,b,c]
 raise ValueError('not synthesizable')
out=[]
for i,line in enumerate(open('wild_b.ans'),1):
 m,n,r,s,*h,a=map(int,line.split()[1:]);B=X[:8]
 gates=[]
 assert B[:6]==list(map(lift,h[:6]))
 for x in h[6:]:gates.append(synth(B,lift(x)))
 t=solve(reduction(B)[0],lift(a));assert t!=None
 gates.append([t^64,t^128,0]);B.append((X[6]^lift(a))&(X[7]^lift(a)))
 for u in m,n,r,s:gates.append(synth(B,ev(u,D[3:])))
 assert rank(B)==17 and rank(B+D[3:7])==17
 assert B[13:17] == ([D[4],D[5]^D[6],D[5],D[3]] if i==2 else [D[4],D[5],D[6],D[3]])
 print(i,'ok',len(gates),flush=True)
 out.append(gates)
json.dump(out,open('sol_gates.json','w'))
