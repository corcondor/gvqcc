"""Construct actual alternative factorizations of Y, then test extension."""
from proof import *
def plans(k,st):
 D,atoms=all_atoms(st);B,K=maketable(D);G=st[2];S=[s for a,b,s in G]
 r,dd,H,Y=params(st);lo=st[0]['ordinary']
 pairs=[(parityrow(b,lo),parityrow(a,lo),s)for a,b,s in G]
 W=[s for s in atoms if s not in S and len(atoms[s])>=3]
 def options(s):
  return sorted(set(tuple(sorted([x,y,x^y])[:2])+(s,)for x,y in itertools.combinations(atoms[s],2)))
 # Replace one or two entire products, solve in the old coordinates.
 best=None;hits=0;count=0
 for d in (1,2):
  for grp in itertools.combinations(W,d):
   for news in itertools.product(*(options(s)for s in grp)):
    E=[reduce(B,tensor(l,s))[1]for a,b,s in news for l in (a,b)]
    eligible=[i for i in range(len(G)) if len(basis([(x>>(2*i))&3 for x in E]))==2]
    for chosen in itertools.combinations(eligible,d):
     count+=1
     I=[2*i+j for i in chosen for j in (0,1)]
     mask=sum(1<<i for i in I)
     A=maketable(x&mask for x in E)[0]
     if len(A)!=2*d:continue
     hits+=1
     X=rows([reduce(A,1<<i)[1] for i in I],2*d)
     V=[comb([H[i]for i in I],m)for m in X]
     impacts=rows(E,len(D))
     changed=[j for j in range(len(G)) if impacts[2*j] or impacts[2*j+1]]
     if best and (len(changed),d)<=best[0]:continue
     h=[v^comb(V,m)for v,m in zip(H,impacts)]
     q=pairs.copy()
     for i,v in zip(I,V):assert not h[i];h[i]=v
     for i,p in zip(chosen,news):q[i]=p
     best=((len(changed),d),q,h,chosen)
 for i,(a,b,s) in enumerate(pairs):
  if len(atoms[s])==7:
   choices=options(s)
  elif len(atoms[s])==1:
   choices=[(l,0,t)for t in atoms if t not in S for l in atoms[t]]
  else:continue
  for news in choices:
   count+=1
   col=[reduce(B,tensor(l,news[2]))[1] for l in news[:2]]
   P=maketable([x&(3<<(2*i)) for x in col+K])[0]
   if len(P)<2:continue
   hits+=1
   V=[comb(H[2*i:2*i+2],m)for m in rows([reduce(P,1<<j)[1] for j in (2*i,2*i+1)],2+len(K))]
   h=[v^comb(V,m)for v,m in zip(H,rows(col+K,len(D)))]
   h[2*i:2*i+2]=V[:2];q=pairs.copy();q[i]=news
   n=sum(h[2*j:2*j+2]!=H[2*j:2*j+2] or j==i for j in range(len(G)))
   if best is None or (n,1)>best[0]:best=((n,1),q,h,(i,))
 assert best
 (n,d),q,h,chosen=best
 def grid(q,h):
  M=[tensor(l,s)for a,b,s in q for l in (a,b)]
  return [comb(M,x)for x in rows(h,75)]
 assert grid(pairs,H)==grid(q,h)
 def rects(q,h):
  return {s:[x^(y) for x,y in zip([a if x else 0 for x in [(h[2*i]>>j)&1 for j in range(75)]],[b if h[2*i+1]>>j&1 else 0 for j in range(75)])] for i,(a,b,s)in enumerate(q)}
 old,new=rects(pairs,H),rects(q,h)
 changed=0;weights=0
 for s in set(old)|set(new):
  a,b=old.get(s,[0]*75),new.get(s,[0]*75)
  changed+=int(a!=b)
  weights+=sum((x^y).bit_count()*s.bit_count() for x,y in zip(a,b))
 return dict(bank=k,tried=count,feasible=hits,replaced=chosen,products_changed=n,directions_changed=changed,individual_bits=weights,net_bits=0,low_output=q,high=[hex(v) for v in h])
if __name__=='__main__':
 w,T=data('cbopt');out=[]
 for k,st in enumerate(T):
  if len(st[0]['ordinary'])==1:continue
  z=plans(k,st);out.append(z);print(k,{i:j for i,j in z.items() if i not in ('low_output','high')},flush=True)
 Path('cross/swaps.json').write_text(json.dumps(out,separators=(',',':')))
