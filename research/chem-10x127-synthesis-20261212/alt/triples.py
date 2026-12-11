from sym import *
import itertools,json
out=[]
for k in [2,3,4,6,8,9,10,12,13,14]:
 lines,c,ii,subs=inspect(k);cs,m,hs,hmr=sym(lines)
 sinks=[j for j,x in enumerate(c) if x[3]<46]
 B=basis(init(k)+[ALL]+[x[2] for j,x in enumerate(c)if j not in sinks])
 ordB=sorted(B,reverse=True)
 def rem(v):
  for j in ordB:
   if (v>>(j-1))&1:v^=B[j][0]
  return v
 n=0;hits=0
 for g in itertools.combinations(sinks,3):
  if m[g[0]]^m[g[1]]^m[g[2]]:continue
  n+=1;vals=[x for j in g for x in c[j][:2]]
  pairs=[(i,j)for i in range(6)for j in range(i)]
  r=[rem(vals[i]&vals[j])for i,j in pairs]
  M=basis(r)
  if len(M)==15:continue
  targets={rem(c[i][2]^c[j][2])for i,j in itertools.combinations(g,2)}
  v=[0]
  for a in vals:v+=[a^z for z in v]
  R=[0]
  for a in r:R+=[a^z for z in R]
  if len(targets.intersection(R))<2:continue
  X=set()
  for a in range(1,64):
   w=[0]
   for y in vals:
    t=rem(v[a]&y);w+=[t^s for s in w]
   X.update(w)
  if len(X.intersection(targets))>=2:
   print('hit',k,g);hits+=1
 print(k,n,hits,flush=True)
 out.append([k,n,hits])
Path('alt/triples.json').write_text(json.dumps(out))
