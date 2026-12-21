from race import *
def optk(p,obj):
 idx,x,w,tr,R,W=obj
 H=p.HH;g=apply(H,x);y=apply(H,w)
 assert len(W)==23
 forced=bs([v[0]for v in R.values() if len(v)==1])
 if len(forced)>=22:return
 U=bs([t&g for t in H]);uH=null([t&g for t in H])
 e,t=red(U,y)
 if e:return
 F=bs([sum(dot(u,l)<<i for i,u in enumerate(uH))^(dot(t,l)<<len(uH)) for l,_ in forced.values()])
 inv=1<<len(uH)
 def ins(B,x):return add(B,x)[0]
 # Check consistency combined with w = gh
 if any(dot(l,t)and not any(dot(l,u)for u in uH)for l,_ in forced.values()):return
 seen=set()
 def rec(B):
  rank0=len(B)
  if rank0>=22 or len(seen)>2400:return
  todo=[]
  for V in R.values():
   if len(V)>1 and not any(not red(B,l)[0]for l in V):todo.append(V)
  if not todo:
   P=[v for v,r in B.values()]
   K=[apply(H,j)for j in orth(P,52)]
   e,z=red(bs([v&g for v in K]),y)
   if e:return
   key=tuple(K)
   if key in seen:return
   seen.add(key);h=apply(K,z)
   Q={yy:[l for l in v if not red(B,l)[0]]for yy,v in R.items()}
   yield (idx,g,h,tr,Q,W,len(K));return
  need=min(todo,key=len);X=set()
  for v in need:
   if any(not red(B,v^t)[0]for t in X):continue
   X.add(v);Z=B.copy();add(Z,v)
   yield from rec(Z)
 yield from rec(forced)
def scan(k,n):
 p=read2(k);T=pickle.load(open(f'sf{k}_{n}.pkl','rb'))
 cache={tuple(orth([v[0]for v in z[4].values()],52))for z in T}
 opt=[];done=set()
 for obj in seeds(p,n):
  for z in optk(p,obj):
   j=tuple(orth([v[0]for v in z[4].values()],52))
   if j in cache:continue
   key=(tuple(z[5]),j)
   if key in done:continue
   done.add(key);opt.append(z)
 print('new',k,n,Counter(z[-1]for z in opt),flush=True)
 opt.sort(key=lambda z:(z[-1],z[1].bit_count()),reverse=True)
 pickle.dump(opt,open(f'sf{k}_{10+n}.pkl','wb'))
if __name__=='__main__':scan(*map(int,sys.argv[1:]))
