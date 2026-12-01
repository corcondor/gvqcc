"""Cache-aware topological scheduling for exact PR510 word macro DAG.
Run in the PR510 reproduction directory.
"""
from collections import Counter
import random,json
import virtual_square as vs

def foot(o): return vs.ca.footprint(o)

def commute(a,b):
 if vs.ca.commute(a,b): return True
 k,*p=a;l,*q=b
 if k in ('mx','recipmx','xor','conv','one') and l in ('mx','recipmx','xor','conv','one'):
  def fp(o):
   k,*a=o
   if k=='conv': return set(a[0])|set(a[1]),set(a[2])
   return set(a[:-1]),{a[-1]}
  r,w=fp(a);s,z=fp(b);return not(r&z or s&w)
 if k in ('ix','sx') and l in ('ix','sx'): return p[0]!=q[1] and q[0]!=p[1]
 if k==l=='frob': return True
 return False

def transition(active,o):
 k,*a=o
 if k in ('ix','sx','recipmx'): return a[0],int(active!=a[0])
 if k=='sw': return (a[1] if active==a[0] else a[0] if active==a[1] else active),0
 if k=='frob': return active,0
 if k=='conv' and (set(a[0])&set(a[1]) or active in a[2]): return None,0
 if active in foot(o)[1]: return None,0
 return active,0

def cost(ops):
 a=None;n=0
 for o in ops: a,d=transition(a,o);n+=d
 return n

def graph(ops):
 n=len(ops);succ=[[] for _ in ops];deg=[0]*n
 for j in range(n):
  for i in range(j):
   if not commute(ops[i],ops[j]):succ[i].append(j);deg[j]+=1
 return succ,deg

def schedule(ops,graph,seed,mode):
 succ,orig=graph;deg=orig.copy();ready={i for i,d in enumerate(deg) if not d};out=[];a=None;r=random.Random(seed);n=len(ops)
 while ready:
  if mode%3==0:rank=lambda i:(transition(a,ops[i])[1],a is not None and transition(a,ops[i])[0] is None,i if mode<3 else r.random())
  elif mode%3==1:rank=lambda i:(0 if ops[i][0] in ('ix','sx','recipmx') and ops[i][1]==a else 1,transition(a,ops[i])[1],a is not None and transition(a,ops[i])[0] is None,i if mode<3 else r.random())
  else:rank=lambda i:(transition(a,ops[i])[1],a is not None and transition(a,ops[i])[0] is None,0 if mode<3 else -len(succ[i]),i if mode<3 else r.random())
  i=min(sorted(ready),key=rank);ready.remove(i);out.append(i);a,_=transition(a,ops[i])
  for j in succ[i]:
   deg[j]-=1
   if not deg[j]:ready.add(j)
 assert len(out)==n
 return out

def search(m=17,tries=64):
 ops=vs.conversion(m);g=graph(ops);rev=ops[::-1];rg=graph(rev)
 best=(cost(ops)+cost(rev),cost(ops),list(range(len(ops))));hist=Counter()
 for i in range(tries):
  for direction in (0,1):
   p=schedule(rev if direction else ops,rg if direction else g,8192+i,i%6)
   if direction:p=[len(ops)-1-j for j in p[::-1]]
   x=[ops[j] for j in p];a,b=cost(x),cost(x[::-1]);hist[(a,b)]+=1
   if (a+b,a)<best[:2]:best=(a+b,a,p);print('BEST',m,a,b,flush=True)
 return ops,best,dict((f'{a},{b}',v) for (a,b),v in hist.items())
if __name__=='__main__':
 for m in (3,5,8,17):
  a,b,h=search(m,36);print('RESULT',m,cost(a),cost(a[::-1]),b[:2],h,flush=True)
  if m==17:open('cache_schedule.json','w').write(json.dumps(dict(baseline=[cost(a),cost(a[::-1])],best=b[:2],order=b[2],histogram=h),indent=2))
