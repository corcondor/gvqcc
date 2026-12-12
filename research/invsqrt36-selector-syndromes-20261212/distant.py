from revised import *
from topo import table
def net():
 H=[771];W=[36,13,17,28,29,8,9,25,30,31,24]
 U=G[:5];p=[]
 def mask(a):return [W[i]for i in inds(a)]
 for a,b,z in reach(H):
  p+=product(mask(a),mask(b),W[len(U)]);U.append(z)
 assert len(U)==10
 M=basis(U)[0]
 controls={};after={}
 for j,lane in enumerate(lanes):
  if j in [2,3]:
   zs=[4,7,2,1,7,2,1,7,2,1,7]
   q,D=table(lane)
   print('B',q)
   after[lane[-1]]=f'SWAP q{q[1]} q{q[2]}'
  else:zs=choices(enum(lane),H)
  for k,i in enumerate(lane):controls[i]=sum(c for l,c in enumerate(classes)if zs[l]>>k&1)
 def ctrl(v):return pulse(mask(solve(M,v)),23)
 p+=ctrl(E[23])+s[19402:19424]+ctrl(E[23])
 cuts=[]
 for i in range(19432,19830):
  if s[i].endswith('q23'):continue
  if i in controls:
   g=ctrl(controls[i]);cuts.append(len(p));p+=g+[s[i]]+g
   if i in after:p.append(after[i])
  else:p.append(s[i])
 cuts.append(len(p))
 avail=W[:10];dest=[36]+fq[1:];A=[f[-1]]+f[1:10];A[8]^=f[0]
 place.one=sym.ALL
 p+=place.change(U,A,avail)
 for i,j in enumerate(dest):
  if avail[i]==j:continue
  k=avail.index(j);p.append(f'SWAP q{avail[i]} q{j}');avail[i],avail[k]=j,avail[i]
 return p,cuts
def insert(p,cuts,targets):
 u=sym.State();u.q=[sym.scalar(z)for z in S[:36]]
 M={};labels=[];start=0
 for cut in [0]+cuts+[len(p)]:
  u.apply(p[start:cut]);start=cut
  Z=[v.get(frozenset(),0)for v in u.q]+[sym.ALL]
  for a in range(37):
   for b in range(a,37):
    v=Z[a]&Z[b]
    if not v:continue
    r=1<<len(labels)
    while v and v.bit_length()in M:
     t,w=M[v.bit_length()];r^=w;v^=t
    if v:
     M[v.bit_length()]=v,r
     labels.append((cut,'NEG'if a==36 else f'Z q{a}' if a==b or b==36 else f'CZ q{a} q{b}'))
  vs=[solve(M,x)for x,coins in targets]
  if all(v!=None for v in vs):
   sel=[(labels[j][0],labels[j][1]+f' if b{b}')for r,(_,bs)in zip(vs,targets)for j in inds(r)for b in bs]
   print('phase sites',len(sel),sel[:6],flush=True)
   for pos,r in sorted(sel,reverse=True):p.insert(pos,r)
   return p
 raise ValueError('phase not found')
def make():
 p,c=net()
 insert(p,c,[(f[0]&V[22],[520,528]),(f[0]&V[32],[526,528])])
 p+=s[19860:19884]
 for j in [519,520,528]:
  p+=on(j,['Z q9','CZ q9 q17'])
 p+=measure(17,2410)+z3(3,0,9,2410)+s[19890:19926]+measure(28,2417)
 v=product([34,36],[16,36],8)+product([18,36],[21,36],9)
 v+=['X q8 if b2410','CCZ q8 q9 q13','X q8 if b2410']
 for a,b,c,d in [(34,16,8,2421),(18,21,9,2422)]:
  v+=measure(c,d)+on(d,[f'X q{a}',f'X q{b}',f'CZ q{a} q{b}',f'X q{b}',f'X q{a}'])
 return p+on(2417,v)+off(2417,z3(18,21,13,2410))
def run():
 p=make()
 u=sym.State();u.apply(s[:19386]);a=u.fork();b=u.fork()
 a.apply(s[19386:19938],True);b.apply(p,True)
 print('differences',[(j,len(x),len(y))for j,(x,y)in enumerate(zip(a.q,b.q))if x!=y],len(a.sign),len(b.sign),len(sym.add(a.sign,b.sign)))
 for k,v in list(sym.add(a.sign,b.sign).items())[:8]:print(k,v.bit_count())
 assert a.q==b.q and a.sign==b.sign and a.rot==b.rot and a.stack==b.stack
 assert len(b.hmr)==len(set(b.hmr))
 different={k for k in a.bits.keys()|b.bits.keys() if a.bits.get(k)!=b.bits.get(k)}
 assert not different.intersection(' '.join(s[19938:]).split())
 print('PASS all',sym.N,'inputs, every outcome, all wires, phases, live classical bits and stack')
 rows=raw[:23]+s[:19386]+p+s[19938:]
 fn='distant36.kmb'
 kickmix.Circuit('\n'.join(rows)+'\n').to_file(fn,format='kmb')
 assert str(kickmix.Circuit.from_file(fn)).splitlines()==rows
 print(count(fn))
 Path('distant.ops').write_text('\n'.join(p)+'\n')
if __name__=='__main__':run()
