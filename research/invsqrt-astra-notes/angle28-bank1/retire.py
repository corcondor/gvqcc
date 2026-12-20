from core import *
from itertools import combinations
def convert(source,dest):
 t=NativeKMB.read(Path(source)/'angle_k_1.kmb')
 h=[i for i,o in enumerate(t.ops)if o.raw==80]
 j=h[-82];z=h[-78]
 assert [t.ops[p].wires[0]for p in h[-82:-78]]==[124,125,126,127]
 k=h[-48]
 seq=t.ops[:j]+[v for v in t.ops[j:z]if v.raw in (17,33)]+t.ops[z:k]
 assert not any(q>=124 for op in seq[j:]for q in op.wires)
 end=t.ops[k:];t.ops=seq
 Q=[]
 for i in (0,1):
  a,_,e,_,_=md.simulate(1,md.getwords(i),False,t)
  assert not any(e);Q.append(a)
 U=[a|(b<<1219)for a,b in zip(*Q)]
 D=[11+i*7+h for i in range(5)for h in range(6)]
 F=[-1]+[q for q in range(124)if q not in D+[4,5,6] and U[q]]
 assert len(F)==62
 U.append((1<<2438)-1)
 C=D+F
 pairs=list(combinations(C,2))+[(-1,-1)]
 B=span([U[r]&U[s] for r,s in pairs])
 print('map',len(F),len(B),len(seq),flush=True);assert len(B)==2438
 for i in range(4):seq.append(Op(80,(124+i,),i))
 for i in range(4):
  for j in ix(express(B,U[124+i])):
   u,v=sorted(pairs[j],reverse=True);seq.append(Op(128,(),None,i) if u<0 else Op(144,(u,),None,i)if v<0 else Op(160,(u,v),None,i))
 t.ops=seq+end;t.header=t.header[:2]+(4,)+t.header[3:]
 dest=Path(dest);dest.mkdir(exist_ok=True);f=dest/'angle_k_1.kmb'
 f.write_bytes(t.to_bytes());t=NativeKMB.read(f)
 for i in (0,1):
  a,_,e,_,_=md.simulate(1,md.getwords(i),False,t)
  assert not any(e) and a==md.addr+md.getwords(1-i)+[0]*82
 print(t.stats())
if __name__=='__main__':convert(*sys.argv[1:])
