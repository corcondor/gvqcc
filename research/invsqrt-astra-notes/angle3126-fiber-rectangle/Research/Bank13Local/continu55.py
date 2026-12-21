from twin import *
def search(k,cap=53):
 D=Hi(k)
 I=pickle.load(open(f'initial{k}.pkl','rb'));T=sorted(pickle.load(open('trial.pkl','rb')),key=lambda s:(len(s[3]),sum(len(q)==1 for q in s[3])))
 p=subprocess.Popen(['./lift'],text=True,stdin=subprocess.PIPE,stdout=subprocess.PIPE)
 def extend(W,Q):
  j=sorted((q[0]for q in Q if len(q)==1))
  j=span(j)
  wX=bs(W)
  # projected coordinates on B mod W compressed to full 55 bits
  Wc=bs([express(D.B,w)for w in W])
  def reduced(x):
   t=0
   for i in sorted(D.B,reverse=True):
    if (x>>i)&1:x^=D.B[i][0];t^=D.B[i][1]
   for i in sorted(Wc,reverse=True):
    if (t>>i)&1:t^=Wc[i][0]
   return t
  def pair(x):
   t=reduced(x)
   a=sum(dot(x,u)<<i for i,u in enumerate(D.pi))
   s=sum(dot(t,q)<<i for i,q in enumerate(j))
   return f"{a^(s<<22)} {t}"
  print(len(W),file=p.stdin)
  for x in W[:-1]:print(*[pair(x&y)for y in W],file=p.stdin)
  V=sorted((q for q in Q if len(q)!=1),key=len)
  print(len(V),file=p.stdin)
  for q in V:print(len(q),*q,file=p.stdin)
  p.stdin.flush()
  out=[]
  while True:
   u,v,z=map(int,p.stdout.readline().split())
   if not u:break
   w=apply(W,u)&apply(W,v)
   assert not red(D.B,w)[0] and red(wX,w)[0]
   tail=[[r for r in q if not dot(r,z)]for q in Q]
   assert all(tail)
   out.append((u,v,w,tail))
  return out
 if not Path("next55.pkl").exists():p.stdin.close();p.wait();return
 for a,b,chain,Q,x,y,w in pickle.load(open('next55.pkl','rb')):
  W=D.H[:20]+[I[chain[0]][2],w]
  print('seed',a,b,chain,len(Q),Counter(map(len,Q)),55-rank([q[0]for q in Q]),flush=True)
  for r in range(6):
   z=extend(W,Q)
   print('step',len(W),len(z),flush=True)
   if not z:break
   u,v,w,Q=max(z,key=lambda item:sum(map(len,item[3])))
   W.append(w)
   pickle.dump((a,b,chain,W,Q),open('extended.pkl','wb'))
 p.stdin.close();p.wait()
if __name__=='__main__':search(13)
