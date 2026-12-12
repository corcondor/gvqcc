from identify import *
V=P[19884];fq=[24,9,30,31,25,29,8,28,17,13]; f=[V[i]for i in fq]+[S[36]]
classes=[v^(f[j-1]if j else 0)for j,v in enumerate(f)]
G=[S[i]for i in [36,13,17,28,29]]+[E[23]]
def enum(c):
 qs=sorted({int(x[1:])for i in c for x in s[i].split()[2:]})
 # compare data at exit of all switches, handling free basis changes within a column
 ii=[(int(a[1:]),int(b[1:]))for i in c for a,b in [s[i].split()[2:]]]
 # need data pre-swap at each step, use evolving difference
 def run(w):
  d=[0]*36
  for j,(i,(a,b))in enumerate(zip(c,ii)):
   t=P[i];v=t[a]^t[b]
   z=(v^d[a]^d[b]if w>>j&1 else 0)^(t[23]&v)
   d[a]^=z;d[b]^=z
  return reduce(int.__or__,d)
 vals=[run(w)for w in range(1<<len(c))]
 return [[j for j,w in enumerate(vals)if not w&x]for x in classes]
def axes():
 # each row of H is in the dual of the control space over 11 classes
 H=span(basis([sum(int(bool(x&u))<<i for i,u in enumerate(G))for x in classes])[1])[1:]
 return H
def ok(O,h):
 a={0}
 for i in inds(h):a={x^y for x in a for y in O[i]}
 return 0 in a
def prefixes(h):return [i for i in range(10)if (h&((2<<i)-1)).bit_count()%2]
if __name__=='__main__':
 H=axes()
 for c in [C[:8:2],C[1:8:2],C[8:11],C[11:14],C[14:21],C[21:]]:
  O=enum(c)
  H=[h for h in H if ok(O,h)]
  print(c[0],O, [prefixes(h)for h in H] if len(H)<9 else len(H))
 print('final',H)
lanes=[C[:8:2],C[1:8:2],C[8:11],C[11:14],C[14:21],C[21:]]
def choices(O,H):
 D={0:[]}
 for i,row in enumerate(O):
  Z={}
  for j in row:
   y=sum(j<<(8*k)for k,h in enumerate(H) if h>>i&1)
   for g,r in D.items():Z.setdefault(g^y,r+[j])
  D=Z
 return D.get(0)
def reach(H):
 U=G[:5]
 R=basis(U)[0]
 def allowed(t):
  return all(not sum(int(bool(t&classes[j])) for j in inds(h))%2 for h in H)
 while len(U)<11-len(H):
  m=range(2,1<<len(U),2)
  m=sorted(m,key=lambda x:(x.bit_count(),x))
  for a,b in combinations(m,2):
   v=lin(U,a)&lin(U,b)
   if rem(R,v) and allowed(v):break
  else:break
  U.append(v);R=basis(U)[0]
  yield a,b,v
if __name__=='__main__':
 for H in [[30,739],[30],[739],[765],[891]]:
  print(H,len(list(reach(H))))
  for c in lanes[::2]:print(choices(enum(c),H))
