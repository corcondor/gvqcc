from sgtest import *
import time
def run(k,nn=6,rmin=0,rmod=1):
 p=setup(k,20)
 T=pickle.load(open(f'sf{k}_{nn}.pkl','rb'))
 H=p.HH
 st=time.time();cnt=Counter();seen=set()
 for r,(idx,g,h,tr,R,W,d) in enumerate(T):
  Q=[s[0]for s in R.values()]
  K=[apply(H,t)for t in orth(Q,52)]
  P=orth(K,77)
  sig=(tuple(W),tuple(K))
  if sig in seen:continue
  seen.add(sig)
  if r%rmod!=rmin:continue
  assert not any(red(bs(K),v)[0]for v in W+[g,h])
  A=[(a,b,apply(H,v))for a,b,v in tr];W=W[:]
  init=23
  V=[[sum(dot(x&y,z)<<i for i,z in enumerate(P))for x in W]for y in W]
  while len(W)<d:
   f=str(len(W))+'\n'+'\n'.join(f'{x&((1<<64)-1)} {x>>64} '+' '.join(map(str,t))for x,t in zip(W,V))
   q=subprocess.run(['./kg']if len(W)==init else ['./direct'],input=f,capture_output=True,text=True)
   if not q.stdout:break
   a,b=map(int,q.stdout.split());z=apply(W,a)&apply(W,b)
   assert red(bs(W),z)[0]and not red(bs(K),z)[0]
   for i,x in enumerate(W):V[i].append(sum(dot(x&z,t)<<j for j,t in enumerate(P)))
   V.append([v[-1] for v in V]+[0]);A.append((a,b,z));W.append(z)
   print('advance',k,r,idx,len(W),d,time.time()-st,flush=True)
   if len(W)>=25:pickle.dump((k,idx,g,h,A,R,W,d),open(f'grow{k}_{nn}_{idx}.pkl','wb'))
  cnt[len(W)]+=1
  if len(W)==d:
   print('success',k,r,idx,d,time.time()-st,flush=True)
   pickle.dump((k,idx,g,h,A,R,W,d),open(f'done{k}_{nn}_{idx}.pkl','wb'))
  if r%10==0:print('status',k,r,cnt,time.time()-st,flush=True)
 print('finish',k,len(seen),cnt,time.time()-st,flush=True)
if __name__=='__main__':run(*map(int,sys.argv[1:]))
