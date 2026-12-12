"""Separate both histories for every active setting of the remaining guards."""
from scan import n,R,KMB,root,NCCZ,SHA,samples,kickmix,sym,np
from inv_guard import audit,NativeKMB
from pathlib import Path
import itertools,json,struct,sys,subprocess,base64,zlib,tempfile
def make():
 k=NativeKMB.read(KMB)
 assert k.stats()['sha256']==SHA
 B,g,*_=audit(k)
 gs=[j for j,o in enumerate(k.ops) if o.raw&127==48]
 coins=[j for j,o in enumerate(k.ops) if o.raw&127==80 and g[j]]
 def deps(v):
  if v<2:return set()
  t,l,h=B.nodes[v]
  return {coins[t]}|deps(l)|deps(h)
 def val(v,ones):
  while v>1:
   t,l,h=B.nodes[v]
   v=h if coins[t] in ones else l
  return v
 tight=json.loads((R/'guard_summary.json').read_text())['tight_indices']
 T={}
 for j in gs:
  if j in tight:continue
  c=max(deps(g[j]))
  # Select the latest coin toggling the guard, unless a different coin is specified.
  if NCCZ==89:c={19672:19615,19721:19590}.get(j,c)
  else:c={20239:20182,20288:20157}.get(j,c)
  T[j]=c
 s=str(kickmix.Circuit.from_file(str(KMB))).splitlines()[23:]
 sym.N=n;sym.ALL=(1<<n)-1;sym.ONE=sym.scalar(sym.ALL)
 a=sym.State();x=samples()
 for j in range(22):
  a.q[j]=sym.scalar(int.from_bytes(np.packbits((x>>j)&1,bitorder='little'),'little'))
 def canonical(expr):
  return {frozenset(t-1 for _,t in m):v for m,v in expr.items()}
 cuts={};delta={};raw={}
 for i,line in enumerate(s):
  if i-1 in T.values():
   cuts[i-1]=[canonical(sym.ONE)]+[canonical(sym.mul(u,v)) for u,v in itertools.combinations_with_replacement(a.q,2)]
  gate,_,b=line.partition(' if ')
  op,*args=gate.split()
  if op in ('CCX','CSWAP','CCZ') and i>=min(T.values()):
   u,v,w=(a.q[int(y[1:])] for y in args)
   if op=='CCZ':raw[i]=canonical(sym.mul(sym.mul(u,v),w))
   else:
    f=a.stack[-1]
    if b:f=sym.mul(f,a.bits.get(b,{}))
    d=sym.mul(f,sym.mul(u,v if op=='CCX' else sym.add(v,w)))
    delta[i]=[canonical(d)]+[canonical(sym.mul(d,v))for v in a.q]
  try:a.apply([line])
  except ValueError as e:
   if str(e)!='unclosed condition':raise
 def apply(p,mask,ones):
  out={}
  for m,v in p.items():
   if (m&mask)<=ones:
    k=m-mask;out[k]=out.get(k,0)^v
  return out
 def union(p):
  return set().union(*p)
 def subsets(mask):
  return (set(v) for l in range(len(mask)+1) for v in itertools.combinations(sorted(mask),l))
 # For i >= h, use all ANF coefficients. At earlier times substitute fixed coins.
 common={}
 for i,ps in delta.items():
  for p in ps:
   for y in p.values():common[y]=max(i,common.get(y,-1))
 for i,p in raw.items():
  for y in p.values():common[y]=max(i,common.get(y,-1))
 jobs=[]
 tail=[19631,19672] if NCCZ==89 else [20198,20239]
 for j,c in T.items():
  if j in (8176,8179):continue
  group=tail if j in tail else [j]
  mask=deps(g[j])|union(raw[j])
  assert c<j and k.ops[c].raw&127==80
  h=max(group)+1
  for i,ps in delta.items():
   if i>=c and any(union(p)&mask for p in ps):h=max(h,i+1)
  for i,p in raw.items():
   if i>=c and union(p)&mask:h=max(h,i+1)
  for ones in subsets(mask):
   if not val(g[j],ones):continue
   other=ones^{c}
   assert not val(g[j],other)
   if j in tail:
    split=19602 if NCCZ==89 else 20169
    assert split in mask and c!=split and ((split in ones)==(j==tail[0]))
    for i in group:
     if i==j:continue
     for a0 in subsets(deps(g[i])-mask):
      assert not val(g[i],a0|ones) and not val(g[i],a0|other)
   ps=cuts[c]+[p for i,ps in delta.items() if c<=i<h for p in ps]+[p for i,p in raw.items() if c<=i<h and i not in group]
   loc=set()
   for z in (ones,other):
    for p in ps:loc.update(apply(p,mask,z).values())
   target=apply(raw[j],mask,ones).get(frozenset(),0)
   meta=dict(ccz=j,group=group,flip=c,fixed=sorted(mask),active=sorted(ones),weight=2.**-len(mask))
   jobs.append((h,loc-{0},target,meta))
  assert sum(m['weight']for _,_,_,m in jobs if m['ccz']==j)==B.prob(g[j])
 # Four distinct joint syndromes for 8176 and 8179 imply >=3 fires over the four settings.
 mask={7671,7973,8108,8156};group=[8176,8179];h=8180
 assert all((union(raw[j])|deps(g[j]))<=mask for j in group)
 def sign(z):
  v=0
  for j in group:
   if val(g[j],z):v^=apply(raw[j],mask,z).get(frozenset(),0)
  return v
 for pre in subsets({7671,7973}):
  for l,r in itertools.combinations(subsets({8108,8156}),2):
   c=min(l^r);ones=pre|l;other=pre|r
   ps=cuts[c]+[p for i,ps in delta.items() if c<=i<h for p in ps]+[p for i,p in raw.items() if c<=i<h and i not in group]
   loc=set()
   for z in (ones,other):
    for p in ps:loc.update(apply(p,mask,z).values())
   target=sign(ones)^sign(other)
   meta=dict(group=group,fixed=sorted(mask),left=sorted(ones),right=sorted(other),weight=0.)
   jobs.append((h,loc-{0},target,meta))
 assert len([m for *_,m in jobs if "left" in m])==24
 assert set(T).isdisjoint(tight) and len(T)+len(tight)==NCCZ
 assert sum(B.prob(g[j])for j in T)==(4.75 if NCCZ==89 else 3.25)
 assert sum(B.prob(g[j])for j in group)==.75
 return sorted(((i,y)for y,i in common.items()),reverse=True),sorted(jobs,key=lambda z:-z[0])
def run(create=False):
 rows,jobs=make()
 if create:
  with tempfile.TemporaryDirectory() as tmp:
   f=Path(tmp)/'input';exe=Path(tmp)/'test'
   with f.open('wb') as o:
    def I(*v):o.write(struct.pack('<'+'i'*len(v),*v))
    def V(x):o.write(x.to_bytes(n//8,'little'))
    I(n,len(rows),len(jobs))
    for i,v in rows:I(i);V(v)
    for h,L,x,m in jobs:
     I(h,len(L))
     for y in sorted(L):V(y)
     V(x)
   subprocess.run(['g++','-O3','-std=c++17','-march=native',str(Path(__file__).with_name('branch.cpp')),'-o',str(exe)],check=True)
   with f.open('rb') as o:buf=subprocess.check_output([str(exe)],stdin=o)
   assert len(buf)==n//8*len(jobs)
 else:prior=json.loads((R/'branch.json').read_text())
 results=[]
 for i,(h,L,x,m) in enumerate(jobs):
  if create:
   b=buf[i*(n//8):(i+1)*(n//8)]
   enc=base64.b64encode(zlib.compress(b,9)).decode()
  else:
   enc=prior['cases'][i]['parity']
   b=zlib.decompress(base64.b64decode(enc))
  w=int.from_bytes(b,'little')
  print(m,'t',h,'support',w.bit_count(),flush=True)
  if w:
   assert w.bit_length()<=n and (w&x).bit_count()%2
   assert not any((w&y).bit_count()%2 for u,y in rows if u>=h)
   assert not any((w&y).bit_count()%2 for y in L)
  results.append(dict(**m,after=h,proved=bool(w),parity=enc))
 joint=all(m['proved'] for m in results if 'left' in m)
 rest=sum(m['weight']for m in results)
 assert rest+0.75==(4.75 if NCCZ==89 else 3.25)
 bound=sum(m['weight']for m in results if m['proved'])+0.75*joint
 first=json.loads((R/'guard_summary.json').read_text())['lower_bound_on_these_ccz']
 assert joint and all(m['proved'] for m in results)
 assert bound==rest+0.75 and first+bound==(40.75 if NCCZ==89 else 30.75)
 out=dict(circuit_sha256=SHA,total=rest+0.75,lower_bound=bound,joint_8176_8179=joint,
          combined_lower_bound=first+bound,cases=results)
 if create:Path('branch.json').write_text(json.dumps(out,indent=2)+'\n')
 else:assert out==prior
 print(out['total'],out['lower_bound'])
if __name__=='__main__':run('--create' in sys.argv)
