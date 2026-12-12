"""Recompute the first carry before c6's measurement in only one branch.
All instruction indices relative to early36.kmb, 23 register declarations excluded.
"""
import sys,hashlib,json,kickmix
from pathlib import Path
base=Path(sys.argv[1] if len(sys.argv)>1 else '..')
sys.path.insert(0,str(base/'base'))
from expected import count
import sym
from inv_guard import audit
from native_kmb import NativeKMB
def build(s):
 assert s[11154]=='HMR q15 b2361' and s[11164]=='HMR q30 b2359'
 # Use b2357 to choose q14=c1 vs q14=0. Set q30=c4+q14.
 y=['PUSH_CONDITION if b2357']+s[11171:11174]+['POP_CONDITION','CX q14 q30']
 # c6 phase with the mixed coordinate q30. c4=q30+q14.
 y+=s[11154:11159]+['CZ q8 q14','CX q14 q18']+s[11159:11162]+['CX q14 q18']+s[11162:11165]
 # If the earlier product was absent, instantiate it exactly when needed.
 y+=['PUSH_CONDITION if b2359','Z q14','BIT_INVERT b2357','PUSH_CONDITION if b2357']+s[11171:11174]+['POP_CONDITION','BIT_INVERT b2357','POP_CONDITION']
 y+=s[11165:11171]+s[11174:11199]
 return s[:11154]+y+s[11199:]
def control():
 r=json.loads((base/'b534.json').read_text())['T']['11034']
 words={sum(((r[str(q)]>>i)&1)<<j for j,q in enumerate([35,16,34,21,18,1,27,7,9])) for i in range(191)}
 missing=set(range(512))-{x^y for x in words for y in words}
 assert len(words)==191 and missing=={256}
 return dict(reachable=191,signals=[35,16,34,21,18,1,27,7,9],injective_affine_kernel_directions=sorted(missing))
if __name__=='__main__':
 parent=base/'early36.kmb';child=Path('row14_mix36.kmb')
 assert hashlib.sha256(parent.read_bytes()).hexdigest()=='49fbf8fb859e21785396a6254db08e4d718f64308341d3b1b56453eda89bdee2'
 parse=lambda p:str(kickmix.Circuit.from_file(str(p))).splitlines()
 t=parse(parent);s=t[23:];w=build(s)
 kickmix.Circuit('\n'.join(t[:23]+w)+'\n').to_file(str(child),format='kmb')
 v=parse(child);r=v[23:]
 a,b=10829,11217;e=b+len(r)-len(s)
 assert v[:23]==t[:23] and s[:a]==r[:a] and s[b:]==r[e:]
 L=sym.State();L.apply(s[:a]);R=L.fork()
 L.apply(s[a:b],True);R.apply(r[a:e],True)
 assert all(len(z.hmr)==len(set(z.hmr)) for z in [L,R])
 diff={k for k in L.bits.keys()|R.bits.keys() if L.bits.get(k)!=R.bits.get(k)}
 assert not diff.intersection(' '.join(s[b:]).split())
 assert L.q==R.q and L.sign==R.sign and L.stack==R.stack and L.rot==R.rot
 def desc(fn,end):
  k=NativeKMB.read(fn);B,G,*_=audit(k)
  paid=lambda x,y:sum(B.prob(G[i]) for i in range(x,y) if k.ops[i].raw&127 in (48,49,50))
  return count(str(fn))|dict(restore=paid(a,11077),row14=paid(11077,end),window=paid(a,end))
 print(json.dumps(dict(affine_compression=control(),parent=desc(parent,b),child=desc(child,e),
  all_inputs=sym.N,symbolic_all_coins=True,data_and_phase_mismatches=0,live_classical_mismatches=0,
  adopted=False,status='PASS'),indent=2))
