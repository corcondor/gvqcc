"""Check the fixed 190-dimensional, all-rank-two family of banks 1 and 7."""
from prep import *
from itertools import combinations
def col(v,x):
 return sum(((v>>(16*x+128*y))&65535)<<(16*y)for y in range(9))
def data(k):
 tr=simulate(k)[1]
 orig=[F]+addr+[getwords(k-1)[i*7+5]^getwords(k-1)[i*7+6]for i in range(5)]
 B=bs(orig+[t[-1]for t in tr])
 S=mat([express(B,v)for v in delta(k)],len(orig)+len(tr))[len(orig):]
 L=[(a,b,S[i])for i,(p,w,a,b,z)in enumerate(tr)if w[-1]<46]
 def lo(f):
  u=0
  for i in range(1,8):
   z=col(f,i)^col(f,0)
   assert z in (0,(1<<144)-1)
   u|=(z&1)<<(i-1)
  return u
 T=[spread(v,s,7)for a,b,s in L for v in(lo(a),lo(b))]
 H=[col(v,0)for a,b,s in L for v in (b,a)]
 assert len(L)==95 and rank(T)==190
 rows=mat(H,144);rows=[t^rows[0]for t in rows]
 assert rank(rows)==143
 # Independently verify the normal mixed target matrix before searching.
 for y,r in enumerate(rows):
  assert apply(T,r)==XX(spread(lo0,1<<j,7) for j,f in enumerate(delta(k))
     for lo0 in [sum(((((f>>(16*x+(y//16)*128+y%16))^(f>>((y//16)*128+y%16))^(f>>(16*x))^f)&1))<<(x-1) for x in range(1,8))])
 P=orth(T,210);B=bs(T)
 def proj(v):return [sum((((e>>(7*i))&v).bit_count()&1)<<i for i in range(30))for e in P]
 slices=[proj(i)for i in range(128)]
 M={};PS=[]
 for x,y in combinations(range(1,128),2):
  if x^y<=y:continue
  out=orth(slices[x]+slices[y],30)
  if not out:continue
  ls=[];basis={}
  for s in vals(out)[1:]:
   a,b=[express(B,spread(v,s,7))for v in (x,y)]
   PS.append((a,b,x,y,s))
   if add(basis,s)[0]:ls.append((a,b))
  M[x,y]=ls
 print(k,'rank-two choices',len(PS))
 return rows,M,PS
def test(k):
 rows,M,PS=data(k)
 flat=[s for ls in M.values()for p in ls for s in p]
 V=[i for i,ls in enumerate(M.values())for p in ls for s in p]
 D=null(flat); a=mat(D,len(flat)); bins=defaultdict(list)
 A=[[e for ab in ls for e in ab]for ls in M.values()]
 for i,m in enumerate(a):bins[m].append(i)
 known=[];groups=[]
 for i,l in enumerate(M.values()):
  B=bs([g for j,g in enumerate(flat)if V[j]!=i])
  if len(l)==1 and any(red(B,v)[0]for v in rows):known+=list(l[0])
  elif len(l)==1:groups.append(i)
 H=orth(known+rows,190)
 print(k,'free',len(H),'known',len(known))
 cliques=[]
 for m,G in bins.items():
  g=sorted({V[i]for i in G if V[i]in groups})
  if len(g)<2:continue
  for i,j in combinations(g,2):
   B=bs([q for t,q in enumerate(flat)if V[t]not in(i,j)])
   assert any(red(B,v)[0]for v in rows)
  cliques.append(g)
 print('cliques',list(map(len,cliques)))
 free=[H]
 for g in sorted(cliques,key=len,reverse=True):
  if max(map(len,free),default=0)<12:break
  next0=[]
  for omit in g:
   for f in free:
    B=[t for u in g if u!=omit for t in A[u]]
    W=[sum(((x&v).bit_count()&1)<<j for j,v in enumerate(f))for x in B]
    J=orth(W,len(f))
    if J:next0.append([apply(f,j)for j in J])
  free=next0;print('remaining',Counter(map(len,free)))
 C={z for F in free for z in vals(F) if z}
 print(k,'candidates',len(C))
 left=[]
 for t in C:
  avail=[u for a,b,x,y,s in PS if not ((a&t).bit_count()&1 or (b&t).bit_count()&1)for u in (a,b)]
  B=bs(avail)
  if all(not red(B,v)[0] for v in rows):left.append((t,len(B)))
 print('survived',len(left),Counter(v for t,v in left))
 return left
if __name__=='__main__':
 for k in (1,7):test(k)
