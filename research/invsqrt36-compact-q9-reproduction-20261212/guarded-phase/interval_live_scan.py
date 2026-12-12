import sym,kickmix,numpy as np,json,inspect,textwrap
S=str(kickmix.Circuit.from_file('early36.kmb')).splitlines()[23:]
src=textwrap.dedent(inspect.getsource(sym.State.apply)).replace("    check(self.stack == [ONE], 'unclosed condition')","    return")
exec(src,sym.__dict__);step=sym.apply
N=8192;sym.N=N;sym.ALL=(1<<N)-1;sym.ONE=sym.scalar(sym.ALL)
xs=np.random.default_rng(9981).integers(1,3133453,N,dtype=np.uint32)
xs[:2048]=np.arange(8192,10240);xs[2048:3072]=np.arange(7168,8192);xs[3072:4096]=np.arange(12288,13312)
t=sym.State()
def pack(v):return int.from_bytes(np.packbits(v,bitorder='little'),'little')
t.q=[sym.scalar(pack(xs>>j&1))for j in range(22)]+[{}for j in range(14)]
I=pack((xs>=8192)&(xs<12288))
R=[]; prev=None
for i,s in enumerate(S):
 if len(t.stack)==1:
  v=tuple(q.get(frozenset(),0) if not any(q) else None for q in t.q)
  if v!=prev:
   a={x:j for j,x in enumerate(v) if x is not None};hits=[]
   for target,inv in ((I,False),(I^sym.ALL,True)):
    for j,x in enumerate(v):
     if x is None:continue
     if x==target:hits.append([j,None,inv])
     elif (k:=a.get(x^target)) is not None and j<k:hits.append([j,k,inv])
   if hits:R.append([i,hits])
  prev=v
 step(t,[s])
print('hit_cuts',len(R),'last',R[-8:],flush=True)
json.dump(dict(inputs=N,hits=R),open('interval_live_scan.json','w'),indent=2)
