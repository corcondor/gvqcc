from labelsb import *
def proceed(k,W,H,L,T,target,name):
 B=bs(H);V=bs(H+[1<<j for j in range(77)if j not in B]);Y=list(L)
 def xy(x):
  m=express(V,x);return m>>52, sum(dot(m,l)<<i for i,l in enumerate(L.values()))
 def ev(x):return sum((x>>y&1)<<i for i,y in enumerate(Y))
 def pp(x,y):
  _,u=xy(x);_,v=xy(y);r,s=xy(x&y)
  return (r|((s^(u&ev(y))^(v&ev(x))^(u&v))<<25)),s
 table=[[pp(a,b)for a in W]for b in W]
 proc=subprocess.Popen(['./double'],stdin=subprocess.PIPE,stdout=subprocess.PIPE,text=True)
 def dump():
  pickle.dump((L,W,T),open(name,'wb'))
 try:
  while len(W)<target:
   print(len(W),file=proc.stdin)
   for j,row in enumerate(table):print(xy(W[j])[1],*(' '.join(map(str,f))for f in row),file=proc.stdin)
   proc.stdin.flush()
   a,b,it=map(int,proc.stdout.readline().split())
   print(name,len(W),it,flush=True)
   if not a:break
   u=apply(W,a);v=apply(W,b);z=u&v
   assert not pp(u,v)[0]and red(bs(W),z)[0]
   T.append((a,b,z))
   for i,t in enumerate(W):table[i].append(pp(t,z))
   table.append([v[-1]for v in table]+[pp(z,z)]);W.append(z)
   dump()
 finally:proc.stdin.close();proc.wait()
