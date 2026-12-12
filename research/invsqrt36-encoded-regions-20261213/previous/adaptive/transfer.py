"""Test the w2 construction separately on each adjacent pair of 8-product rows.
Run python transfer.py early36.kmb path/to/base
"""
import re,sys
if len(sys.argv)==3:sys.argv.insert(2,'-')
from paired_emit import *
ORDER=[24,29,25,31,22,32,0,3,4,19,2,11,6,5,10,33,12,20,8,26,23,7]
def relabel(v,j):
 dst=ORDER[j:j+12] if j>=0 else [19,24,29,25,31,22,32,0,3,4,19,2]
 qmap=dict(zip(ORDER[:12],dst))
 def replace(m):
  ch=m[1];k=int(m[2])
  if ch=='q':k=qmap.get(k,k)
  elif 424<=k<=437:k-=7*j
  elif 2212<=k<=2230:k+=12*j
  return ch+str(k)
 if j==-1:
  # Row 1 has y0 already XORed with its incoming carry. Its selector
  # is also the output target of row 2, unlike all later interfaces.
  v=['CX q24 q29']+[x for x in v if x not in ('X q24','CX q2 q24')]
 return [re.sub(r'\b([qb])(\d+)\b',replace,x) for x in v]

def runall(parent):
 p=pathlib.Path(parent)
 assert hashlib.sha256(p.read_bytes()).hexdigest()=='49fbf8fb859e21785396a6254db08e4d718f64308341d3b1b56453eda89bdee2'
 txt=str(kickmix.Circuit.from_file(str(p))).splitlines();head=txt[:23];s=txt[23:]
 v=generate(s)[26:]
 state=sym.State();prev=0;log=[]
 import tempfile
 B0,G0,*_=audit(NativeKMB.read(p))
 K0=NativeKMB.read(p)
 with tempfile.TemporaryDirectory() as temp:
  for j in range(-1,11):
   a=9339+125*j if j>=0 else 9224
   b=9561+125*j
   state.apply(s[prev:a]);prev=a
   y=relabel(v,j)
   child=pathlib.Path(temp)/f'transfer{j+2}.kmb'
   kickmix.Circuit('\n'.join(head+s[:a]+y+s[b:])+'\n').to_file(str(child),format='kmb')
   raw=str(kickmix.Circuit.from_file(str(child))).splitlines()
   t=raw[23:];e=a+len(y)
   assert raw[:23]==head and s[:a]==t[:a] and s[b:]==t[e:]
   L=state.fork();R=state.fork()
   L.apply(s[a:b],True);R.apply(t[a:e],True)
   assert all(len(z.hmr)==len(set(z.hmr)) for z in [L,R])
   delta=sym.add(L.sign,R.sign)
   dif=[i for i in range(36) if L.q[i]!=R.q[i]]
   diffbits={x for x in L.bits.keys()|R.bits.keys() if L.bits.get(x,{})!=R.bits.get(x,{})}
   live=diffbits.intersection(' '.join(s[b:]).split())
   assert not (delta or dif or live or L.rot or R.rot or L.stack!=R.stack),(j,list(delta),dif,live)
   K=NativeKMB.read(child);B,G,*_=audit(K)
   paid=lambda k,B,G,last:sum(B.prob(G[r]) for r in range(a,last) if k.ops[r].raw&127 in (48,49,50))
   log.append(dict(rows=[j+2,j+3],interval=[a,b],parent_paid=paid(K0,B0,G0,b),candidate_paid=paid(K,B,G,e),
     qubits=K.header[1],sha256=hashlib.sha256(child.read_bytes()).hexdigest(),status='PASS'))
 print(json.dumps(dict(inputs=sym.N,independent_tests=True,all_coins_symbolic=True,intervals_end_exclusive=True,
 zero_mismatch_checks=['data','sign','live classical bits','condition stack','prefix and suffix','registers'],
 pairs=log),indent=2))
if __name__=='__main__': runall(sys.argv[1] if len(sys.argv)>1 else '../early36.kmb')
