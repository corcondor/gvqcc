"""Complete the remaining coordinates with pairs of fixed histories."""
from scan import R,root,n,samples,SHA,KMB,NCCZ
from inv_guard import audit,NativeKMB
from collections import Counter
import numpy as np
from pathlib import Path
import json,base64,zlib,tempfile,subprocess,sys,struct,itertools
k=NativeKMB.read(KMB)
assert k.stats()['sha256']==SHA
B,g,depth,_,_=audit(k)
var={}
j=0
for i,o in enumerate(k.ops):
 if o.raw&127==80 and g[i]:
  var[i]=j;j+=1
assert j==B.nvars
cases={13637:(13628,()),17743:(17684,()),20198:(20195,(20169,)),20239:(20182,()),20288:(20157,())}
if NCCZ==89:
 cases={11569:(11563,()),12045:(12039,()),13187:(13178,()),17190:(17131,()),19631:(19628,(19602,)),19672:(19615,()),19721:(19590,())}
def trajectory(coin,other):
 val=[0,1]
 ones={var[j] for j in other}
 for v,l,h in B.nodes[2:]:val.append(val[h if v in ones else l])
 assert val[g[coin]]
 x=samples()
 q=[int.from_bytes(np.packbits((x>>i)&1,bitorder='little'),'little') for i in range(22)]+[0]*14
 one=(1<<n)-1
 free={one}
 vals={}
 for i,o in enumerate(k.ops):
  if i==coin+1:
   free.update(x&y for x,y in itertools.combinations_with_replacement(q,2))
  if not val[g[i]]:continue
  w=o.wires;r=o.raw&127
  if r==17:q[w[0]]^=one
  elif r==33:q[w[1]]^=q[w[0]]
  elif r==34:a,b=w;q[a],q[b]=q[b],q[a]
  elif r==80:q[w[0]]=0
  elif r in (49,50):
   a,b,c=w
   if r==49:q[c]^=q[a]&q[b]
   else:
    y=q[a]&(q[b]^q[c]);q[b]^=y;q[c]^=y
   if i>coin:
    for h in (w[2:] if r==49 else w[1:]):free.update(v&q[h] for v in q)
  elif r==48 and i in cases:vals[i]=q[w[0]]&q[w[1]]&q[w[2]]
  else:assert r in (0,1,16,19,32,48,66)
 return free,vals
def build(exe,rows,d):
 records=struct.pack('<iii',n,len(rows),1)+b''.join(struct.pack('<i',0)+w.to_bytes(n//8,'little') for w in [*sorted(rows),d])
 z=subprocess.run([str(exe)],input=records,stdout=subprocess.PIPE,stderr=subprocess.PIPE,check=True)
 rank=int(z.stderr.split()[-2]);return int.from_bytes(z.stdout,'little'),rank
def verify(create=False):
 results=[];fixed=json.loads((R/'dual.json').read_text())['ruled_out_for_joint_deletion']
 with tempfile.TemporaryDirectory() as tmp:
  exe=Path(tmp)/'eliminate'
  if create:subprocess.run(['g++','-std=c++17','-O3','-march=native',str(Path(__file__).with_name('eliminate.cpp')),'-o',str(exe)],check=True)
  else:proof=json.loads((R/'pairs.json').read_text())
  for i,(j,bg) in cases.items():
   a,aa=trajectory(j,bg)
   b,bb=trajectory(j,bg+(j,))
   rows=(a|b)-{0}
   diff={t:aa.get(t,0)^bb.get(t,0) for t in cases}
   assert [t for t,d in diff.items() if d]==[i]
   if create:w,rank=build(exe,rows,diff[i])
   else:
    old=proof['cases'][len(results)]
    w=int.from_bytes(zlib.decompress(base64.b64decode(old['parity'])),'little');rank=old['rank']
   print(i,j,len(rows),rank,w.bit_count(),flush=True)
   assert w.bit_length()<=n and (w&diff[i]).bit_count()%2 and not any((w&r).bit_count()%2 for r in rows)
   results.append(dict(ccz=i,changed_HMR=j,other_ones=list(bg),num_rows=len(rows),rank=rank,support=w.bit_count(),parity=base64.b64encode(zlib.compress(w.to_bytes(n//8,'little'),9)).decode() if create else old['parity']))
  assert sorted(fixed+list(cases))==[j for j,o in enumerate(k.ops) if o.raw&127==48]
  result=dict(status='PASS',circuit_sha256=SHA,inputs=n,preceding_rank=len(fixed),full_rank=len(fixed)+len(cases),cases=results)
  if create:Path('pairs.json').write_text(json.dumps(result,indent=2)+'\n')
  else:assert result==proof
  print(f'All {NCCZ} deletion variables constrained.')
if __name__=='__main__':verify('--create' in sys.argv)
