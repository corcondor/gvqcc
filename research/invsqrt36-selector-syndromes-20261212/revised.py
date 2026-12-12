from network import *
from build import bit,off,on,z3,measure,product,pulse,raw,count
import place
def synth(H):
 # Keep control qubits untouched until all data permutations are complete.
 W=[36,13,17,28,29,8,9,24,25,30,31]
 U=G[:5];p=[]
 def mask(a):return [W[i]for i in inds(a)]
 for a,b,z in reach(H):
  p+=product(mask(a),mask(b),W[len(U)]);U.append(z)
 assert len(U)==11-len(H)
 M=basis(U)[0]
 controls={}
 for lane in lanes:
  zs=choices(enum(lane),H)
  for j,i in enumerate(lane):controls[i]=sum(c for l,c in enumerate(classes) if zs[l]>>j&1)
 def ctrl(v):return pulse(mask(solve(M,v)),23)
 p+=ctrl(E[23])+s[19402:19424]+ctrl(E[23])
 cuts=[]
 for i in range(19432,19830):
  if s[i].endswith('q23'):continue
  if i in controls:
   g=ctrl(controls[i]);cuts.append(len(p));p+=g+[s[i]]+g
  else:p.append(s[i])
 cuts.append(len(p))
 for j in range(len(U),11):
  # one omitted dimension is f1. For the four-product prefix regenerate f5 from f6 (f5+f7).
  if len(U)==10:break
  a=solve(basis(U)[0],f[6]);b=solve(basis(U)[0],f[5]^f[7]^f[10])
  p+=product(mask(a),mask(b),W[j]);U.append(f[5])
 if H[0]==30:
  # Complete 9-dimensional prefix basis with q31 blank
  avail=W[:10]
  dest=[36,24,9,30,25,29,8,28,17,13];A=[f[-1],f[0],f[1]^f[3],f[2]]+f[4:10]
 else:
  # Other 5-product choices are materialized for the cost comparison.
  for a,b in combinations(range(2,1<<len(U),2),2):
   v=lin(U,a)&lin(U,b)
   if rem(basis(U)[0],v):break
  p+=product(mask(a),mask(b),W[len(U)]);U.append(v)
  avail=W[:];dest=[36]+fq;A=[f[-1]]+f[:10]
 place.one=sym.ALL
 p+=place.change(U,A,avail)
 for i,j in enumerate(dest):
  if avail[i]==j:continue
  k=avail.index(j);p.append(f'SWAP q{avail[i]} q{j}');avail[i],avail[k]=j,avail[i]
 return p,cuts
def disperse(H):
 p,cuts=synth(H)
 if H[0]!=30:return p+s[19860:19938]
 u=sym.State();u.q=[sym.scalar(z)for z in S[:36]]
 Q=[f[1]&V[3]];M={};labels=[];start=0
 for cut in [0]+cuts:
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
  val=solve(M,Q[0])
  if val!=None:
   sel=[labels[j]for j in inds(val)]
   print(H,'phase',len(sel),sel[:6],flush=True)
   for pos,r in sorted(sel,reverse=True):p[pos:pos]=[r+' if b519',r+' if b520']
   break
 else:raise ValueError('phase unavailable')
 p+=[r for r in s[19860:19884]if not r.startswith('CZ q9 q3')]
 # f3 = (f1+f3)+f2 + (f1+f3)f2.
 for b in [17,1618]:p+=on(b,['Z q9','Z q30','CZ q9 q30'])
 p+=measure(24,2410)
 p+=on(2410,product([30],[9,36],31)+z3(3,0,31,2410)+['CX q31 q9','SWAP q31 q9'])
 # q9=f1 or f1+f3, q31=f3 or 0.
 p+=measure(9,2411)+z3(19,4,30,2411)+measure(30,2412)
 p+=on(2410,z3(5,6,31,2412)+measure(31,2413)+z3(11,2,25,2413))
 v=product([5,36],[6,36],31)+product([11,36],[2,36],9)
 v+=['X q31 if b2411','CCZ q31 q9 q25','X q31 if b2411']
 for a,b,c,d in [(5,6,31,2421),(11,2,9,2422)]:
  v+=measure(c,d)+on(d,[f'X q{a}',f'X q{b}',f'CZ q{a} q{b}',f'X q{b}',f'X q{a}'])
 p+=off(2410,on(2412,v)+off(2412,z3(11,2,25,2411)))
 return p+s[19908:19938]
def build():
 t=sym.State();t.apply(s[:19386]);a=t.fork();a.apply(s[19386:19938],True)
 for H in [[30,739],[30],[739],[765],[891]]:
  p=disperse(H)
  b=t.fork();b.apply(p,True)
  print(H,'q',[(i,len(x),len(y))for i,(x,y)in enumerate(zip(a.q,b.q))if x!=y],'sign',[(k,v.bit_count())for k,v in list(sym.add(a.sign,b.sign).items())[:3]],flush=True)
  if a.q!=b.q or a.sign!=b.sign:continue
  assert a.rot==b.rot and a.stack==b.stack and len(b.hmr)==len(set(b.hmr))
  bad={k for k in a.bits.keys()|b.bits.keys()if a.bits.get(k)!=b.bits.get(k)}
  assert not bad.intersection(' '.join(s[19938:]).split())
  print('PASS 8192 sample inputs, arbitrary HMR outcomes, data, stack and phases',flush=True)
  fn='orbit'+'_'.join(map(str,H))+'.kmb'
  rows=raw[:23]+s[:19386]+p+s[19938:]
  kickmix.Circuit('\n'.join(rows)+'\n').to_file(fn,format='kmb')
  assert str(kickmix.Circuit.from_file(fn)).splitlines()==rows
  print(fn,count(fn),flush=True)
if __name__=='__main__':build()
