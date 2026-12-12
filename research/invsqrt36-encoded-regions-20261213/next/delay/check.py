import sys,hashlib,kickmix,numpy as np,json,subprocess,itertools,struct
from pathlib import Path
here=Path(__file__).resolve().parent
p=here.parent/'late_fold'/'late_fold36.kmb'
assert hashlib.sha256(p.read_bytes()).hexdigest()=='9576f01e2447807f08650db3cfa348f3ecfa6534de9053c04931ee72082b2c24'
s=str(kickmix.Circuit.from_file(str(p))).splitlines()[23:]
assert s[14172]=='HMR q15 b1464' and s[14182]=='HMR q9 b1795' and s[14190]=='CCX q5 q10 q24' and s[14201]=='POP_CONDITION'
def replay(ids,cut):
 local=None
 assert all(1<=int(i)<=3133452 for i in ids) and len(set(ids))==len(ids)
 q=[int.from_bytes(np.packbits((ids>>i)&1,bitorder='little'),'little') for i in range(22)]+[0]*14
 o=(1<<len(ids))-1
 sys.path.insert(0,str(Path(sys.argv[1]) if len(sys.argv)>1 and not sys.argv[1].startswith('--') else here.parent/'base'))
 import sym
 sym.N=len(ids);sym.ALL=o;sym.ONE={frozenset():o}
 state=sym.State();state.q=[sym.scalar(x) for x in q]
 cols=set();n=0
 def directions():return {o}|{v for f in state.q for v in f.values()}
 for i,row in enumerate(s):
  if 14183<=i<14202:continue
  if i==14073:
   assert all(not k for d in state.q for k in d)
   local=[state.q[j][frozenset()] for j in (5,10,33,6,29,25,31,22,32)]
  if i==cut and cut==14233:
   e=[d[frozenset()] for j,d in enumerate(state.q) if d and j not in (5,10,33,6,29,25,31,22,32)]
   a,b,c,d,*ys=local;p=a&(b^c);r=p&(o^b);Y=[]
   carry=[d]
   for j,u in enumerate([o^a^c,a^b^c,o^b^p,c^r,r]):
    z=ys[j]^carry[-1]^(o if j==3 else 0)
    carry.append(carry[-1]^((carry[-1]^u)&z))
    Y.append(z^u)
   cross={x&y for x in e for y in [p,r]+carry[1:]}
  if i==cut and cut!=14233:
   idx=int(row.split()[1][1:]);assert all(not k for d in state.q for k in d)
   t=state.q[idx][frozenset()]
  try:state.apply([row])
  except ValueError as e:
   if str(e)!='unclosed condition':raise
  if i==cut:
   if cut==14233:
    assert all(not k for qmask in state.q for k in qmask)
    assert [state.q[j][frozenset()] for j in (5,10,33,6,29,25,31,22,32)]==[a^o,b^o,c,d]+Y
   cols.update(a&b for a,b in itertools.combinations_with_replacement(directions(),2))
  elif i>cut and row.split()[0] in ('CCX','CSWAP'):
   n+=1
   w=[int(q[1:]) for q in row.split() if q.startswith('q')]
   for a in w[-(1 if row.startswith('CCX') else 2):]:
    for v in state.q[a].values():cols.update(v&b for b in directions())
 assert state.stack==[sym.ONE]
 if cut==14233:
  assert all(not k for d in state.q for k in d)
  table=[o]
  for x in local:table=[y&(o^x) for y in table]+[y&x for y in table]
  assert len(table)==512 and 0 not in table
  return cols,table,n,cross
 return cols,t,n
def build(cut):
 ids=np.random.default_rng(6173).choice(3133452,16384,replace=False)+1
 cols,t,n=replay(ids,cut)
 print('building',cut,len(cols),n,flush=True)
 wire=struct.pack('<ii',len(ids),len(cols))+b''.join(x.to_bytes(len(ids)//8,'little')for x in list(cols)+[t])
 rank,z,*mask=map(int,subprocess.check_output([str(here/'dual')],input=wire).split())
 print('rank',rank,z,len(mask),flush=True)
 assert z>=0
 return dict(cut=cut,suffix_end=len(s),sample_size=len(ids),sample_rank=rank,nonlinear_steps=n,witness=[int(ids[k])for k in mask])
def rank(cols,table,n):
 out=[]
 for ext in [[],table]:
  stream=struct.pack('<ii',n,len(cols)+len(ext))+b''.join(x.to_bytes(n//8,'little')for x in list(cols)+ext+[0])
  out.append(int(subprocess.check_output([str(here/'dual')],input=stream).split()[0]))
 return out
def saturation():
 ids=np.random.default_rng(6173).choice(3133452,16384,replace=False)+1
 cols,t,n,cross=replay(ids,14233)
 rows=[]
 for label,W in [('future',cols),('future_and_external',cols|cross)]:
  v,w=rank(W,t,len(ids))
  assert len(t)+v-w==46
  rows.append(dict(model=label,rank=v,rank_with_all_local_indicators=w,intersection=len(t)+v-w))
 rec=dict(suffix_start=14234,suffix_end=len(s),sample_size=len(ids),local_words=len(t),
          future_nonlinear_steps=n,cross_terms=len(cross),tests=rows)
 print(json.dumps(rec,indent=2))
if __name__=='__main__':
 if '--rank' in sys.argv:saturation()
 else:
  for cut in [14172,14182]:
   f=here/f'parity_{cut}.json'
   if '--build' in sys.argv:f.write_text(json.dumps(build(cut))+'\n')
   info=json.loads(f.read_text());ids=np.asarray(info['witness'])
   cols,t,n=replay(ids,cut)
   assert t.bit_count()%2==1 and all(x.bit_count()%2==0 for x in cols)
   print('PASS',cut,len(s),'inputs',len(ids),'nonlinear',n,'checked',len(cols),flush=True)
