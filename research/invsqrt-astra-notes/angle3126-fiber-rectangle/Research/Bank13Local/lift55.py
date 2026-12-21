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
 s2=[]
 for i,(a,b,chain,Q)in enumerate(T):
  if len(Q)>cap:break
  if len(Q)<55 or sum(len(x)==1 for x in Q)>11:continue
  W=D.H[:20]+[I[chain[0]][2]]
  z=extend(W,Q)
  if i%20==0:print(i,len(Q),len(s2),flush=True)
  for u,v,w,tail in z:
   s2.append((a,b,chain,tail,u,v,w))
   print('extend',i,u,v,w,flush=True)
   pickle.dump(s2,open('next55.pkl','wb'))
 p.stdin.close();p.wait()
 print('total',i,len(s2))
if __name__=='__main__':search(13,int(sys.argv[1]))
