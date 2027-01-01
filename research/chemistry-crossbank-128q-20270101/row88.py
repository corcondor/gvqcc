"""Coupled h=3 changes, using the new per-product planes and direction sets."""
from group import *
def experiment(group,plans,T,w):
 h=3;offset=0;D=[];U=[];index={}
 for k in group:
  q=plans[k]['low_output']
  index[k]=len(D)
  D.extend(tensor(l,s)<<(552*offset)for a,b,s in q for l in (a,b))
  offset+=1
 # Restrict changes to low bits of 5 words per address, use identical changes
 # on the input of the following bank. Freeze the last word set on triples before a heavy bank. Bank 6 is local.
 for k in group:
  if k==group[-1] and k!=14 and len(group)>1:continue
  for c in range(1,16):
   for i in range(5):
    for bit in range(5):
     e=0
     for j in (k,k+1):
      if j not in group:continue
      lo=T[j][0]['ordinary']
      if c in lo:e^=1<<(552*group.index(j)+46*(lo.index(c)-1)+11+7*i+bit)
     if e:U.append((e,k,c,i,bit))
 for b in range(1,6):
  X=[u for u in U if u[4]<b]
  _,K=maketable(D+[x[0]for x in X])
  K=basis(v for v in K if v>>len(D))
  if len(K)<10:continue
  rng=random.Random(group[0]);best=None
  for step in range(10000):
   v=comb(K,rng.getrandbits(len(K))) if step>=len(K) else K[step]
   part={};weights=0
   for k in group:
    terms=plans[k]['low_output'];u=v>>index[k]&((1<<(2*len(terms)))-1)
    active=0;raw=net=0
    for i,(a,d,s) in enumerate(terms):
     l=(a if u>>(2*i)&1 else 0)^(d if u>>(2*i+1)&1 else 0)
     active+=bool(l);raw+=l.bit_count()*s.bit_count();net^=tensor(l,s)
    if active<88:break
    weights+=net.bit_count()
    part[k]=dict(controls=hex(u),active=active,raw=raw,net=net.bit_count())
   if len(part)!=len(group):continue
   edits={};delta=0
   for j in bits(v>>len(D)):
    e,k,c,i,bit=X[j];key=(16*h+c,5*k+i)
    edits[key]=edits.get(key,0)^(1<<bit);delta^=e
   assert delta==comb(D,v&((1<<len(D))-1))
   changes=[[a,i,int(w[a,i]),int(w[a,i])^m]for (a,i),m in sorted(edits.items())]
   cost=sum((x-y)**2 for a,i,x,y in changes)
   key=(cost,weights)
   if not best or key<best[0]:best=key,dict(group=group,bit_limit=b,kernel=len(K),delta2=cost,edits=changes,banks=part)
  if best:return best[1]
 return dict(group=group,found=False)
if __name__=='__main__':
 w,T=data('cbopt')
 plans={z['bank']:z for z in json.loads(Path('cross/swaps.json').read_text())}
 out=[]
 for G in [[2,3,4],[8,9,10],[12,13,14],[6]]:
  z=experiment(G,plans,T,w);out.append(z);print({k:v for k,v in z.items() if k!='edits'},flush=True)
 Path('cross/row88.json').write_text(json.dumps(out,indent=1))
