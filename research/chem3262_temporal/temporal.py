"""Commutation-aware paid grouping and critical-path scheduling. HMR order and guard versions preserved."""
from native_kmb import NativeKMB,Op
from pathlib import Path
from collections import Counter,defaultdict
import heapq,hashlib,json,shutil,argparse
PAID={48,49,50}
def access(o):
 t=o.raw&127;q=o.wires
 if t in (17,33,49):
  assert o.condition is None
  a=[(x,0) for x in q[:-1]]+[(q[-1],1)]
 elif t in (16,32,48,0):a=[(x,0) for x in q]
 elif t in (34,80):a=[(x,2) for x in q]
 else:raise ValueError(o)
 if o.condition is not None:a.append((('c',o.condition),0))
 if o.measurement is not None:a.append((('c',o.measurement),2))
 return a

def group(ops):
 seen=defaultdict(lambda:[-1,-1,-1]);groups={};equal={};remove=set();heads={};stats=Counter()
 for i,o in enumerate(ops):
  acc=access(o);t=o.raw&127
  conflict=max((max(v for j,v in enumerate(seen[w]) if k==2 or j==2 or j!=k) for w,k in acc),default=-1)
  key=(o.raw,tuple(sorted(o.wires)) if t in (16,32,48,34) else (tuple(sorted(o.wires[:-1]))+(o.wires[-1],) if t==49 else o.wires),o.condition)
  if t in (17,33,49,16,32,48,0,34):
   j=equal.get(key,-1)
   if j>=0 and j>conflict and j not in remove and j not in heads:
    remove.update((j,i));stats['cancel_paid' if t in PAID else 'cancel_free']+=2;equal.pop(key,None)
   elif t==49:
    ctl=tuple(sorted(o.wires[:2]));j=groups.get(ctl,-1)
    if j>=0 and j>conflict and j not in remove:
     heads.setdefault(j,[ops[j].wires[-1]]).append(o.wires[-1]);remove.add(i);stats['joined_ccx']+=1
    else:groups[ctl]=i;equal[key]=i
   else:equal[key]=i
  for w,k in acc:seen[w][k]=i
 out=[]
 for i,o in enumerate(ops):
  if i in remove:continue
  if i not in heads:out.append(o);continue
  ts=[t for t,n in Counter(heads[i]).items() if n%2];ctl=tuple(sorted(o.wires[:2]))
  if ts:
   pivot=ts[0];pre=[Op(33,(pivot,t)) for t in ts[1:]];out.extend(pre+[Op(49,(*ctl,pivot))]+pre[::-1])
  stats['group_count']+=1
 return out,dict(stats)

def dag(ops):
 succ=[];pred=[];real=[];groups={};last_h=-1
 def node(parents,op=None):
  k=len(succ);p=set(parents);succ.append([]);pred.append(len(p));real.append(op)
  for j in p:succ[j].append(k)
  return k
 for o in ops:
  parents=[];nexts=[]
  for w,k in access(o):
   if w not in groups:groups[w]=[k,-1,[]]
   g=groups[w]
   if g[0]!=k or k==2:
    if g[2]:g=[k,node(g[2]),[]];groups[w]=g
    else:g[0]=k
   if g[1]>=0:parents.append(g[1])
   nexts.append(g)
  if o.raw==80 and last_h>=0:parents.append(last_h)
  n=node(parents,o)
  if o.raw==80:last_h=n
  for g in nexts:g[2].append(n)
 return succ,pred,real

def metrics(c,ops,weights=(1,1,1)):
 q=[0]*c.header[1];w=[0]*c.header[2];r=w.copy()
 for o in ops:
  t=o.raw&127;a=max((q[j] for j in o.wires),default=0)
  if o.condition is not None:a=max(a,w[o.condition])
  if o.measurement is not None:a=max(a,w[o.measurement],r[o.measurement])
  a+=weights[0] if t in PAID else weights[1] if t==80 else weights[2]
  for j in o.wires:q[j]=a
  if o.condition is not None:r[o.condition]=max(r[o.condition],a)
  if o.measurement is not None:w[o.measurement]=r[o.measurement]=a
 return max(q+w+r)

def schedule(c,ops,weights=(1,1,1),mode=0):
 succ,ind,real=dag(ops);n=len(real);tail=[0]*n;dur=[0 if o is None else weights[0] if o.raw&127 in PAID else weights[1] if o.raw&127==80 else weights[2] for o in real]
 for i in range(n-1,-1,-1):tail[i]=dur[i]+max((tail[j] for j in succ[i]),default=0)
 ready=[];wait=[0]*n;qt=[0]*c.header[1];wt=[0]*c.header[2];rt=wt.copy();order=[]
 def push(i):heapq.heappush(ready,(-tail[i],i))
 for i,x in enumerate(ind):
  if x==0:push(i)
 def start(i):
  o=real[i];a=wait[i]
  if o is None:return a
  for q in o.wires:a=max(a,qt[q])
  if o.condition is not None:a=max(a,wt[o.condition])
  if o.measurement is not None:a=max(a,wt[o.measurement],rt[o.measurement])
  return a
 cnt=0
 while ready:
  if mode:
   take=[heapq.heappop(ready) for _ in range(min(mode,len(ready)))];i=min((x[1] for x in take),key=lambda j:(start(j),-tail[j],j))
   for x in take:
    if x[1]!=i:heapq.heappush(ready,x)
  else:_,i=heapq.heappop(ready)
  o=real[i];a=start(i);b=a+dur[i]
  if o is not None:
   order.append((a,cnt,o))
   for q in o.wires:qt[q]=b
   if o.condition is not None:rt[o.condition]=max(rt[o.condition],b)
   if o.measurement is not None:wt[o.measurement]=rt[o.measurement]=b
  cnt+=1
  for j in succ[i]:
   wait[j]=max(wait[j],b);ind[j]-=1
   if not ind[j]:push(j)
 assert cnt==n
 out=[o for a,j,o in sorted(order,key=lambda x:x[:2])]
 assert len(out)==len(ops) and [o for o in out if o.raw==80]==[o for o in ops if o.raw==80]
 return out

def sha(p):return hashlib.sha256(Path(p).read_bytes()).hexdigest()
def main():
 ap=argparse.ArgumentParser();ap.add_argument('src',type=Path);ap.add_argument('out',type=Path);ap.add_argument('--fast',action='store_true');a=ap.parse_args();a.out.mkdir(parents=True,exist_ok=True);rec=[]
 for k in range(15):
  p=a.src/f'angle_k_{k}.kmb';c=NativeKMB.read(p);old=c.ops;assert c.to_bytes()==p.read_bytes()
  def metric(os):return (sum(o.raw&127 in PAID for o in os),metrics(c,os),len(os))
  initial=metric(old);best=initial;best_ops=old;name='original';tr=[];grouped,st=group(old)
  for label,base in [('original',old),('group',grouped)]:
   for w,mode in [((1,1,1),0),((1,1,1),8),((10,10,1),0),((10,50,1),8)] if not a.fast else [((1,1,1),0),((1,1,1),8)]:
    out=schedule(c,base,w,mode);m=metric(out);tr.append([label,str(w),mode,list(m)])
    if m<best:best=m;best_ops=out;name=f'{label}:{w}:{mode}'
   m=metric(base)
   if m<best:best=m;best_ops=base;name=label
  c.ops=best_ops;d=a.out/p.name;d.write_bytes(c.to_bytes());assert NativeKMB.read(d).ops==best_ops
  rec.append(dict(bank=k,before=initial,after=best,selected=name,grouping=st,grouped=metric(grouped),weighted_before=[metrics(c,old,w) for w in ((10,10,1),(10,50,1),(1,0,0))],weighted_after=[metrics(c,best_ops,w) for w in ((10,10,1),(10,50,1),(1,0,0))],sha_before=sha(p),sha_after=sha(d),trials=tr))
  print(k,initial,'->',best,name,st,flush=True);(a.out/'schedule_receipt.json').write_text(json.dumps(rec,indent=2))
 shutil.copy2(a.src/'submission.npz',a.out/'submission.npz')
if __name__=='__main__':main()
