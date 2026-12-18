"""Independent 128Q prefix check using the other 228-product witness supplied as extension.json."""
from search5 import *
from itertools import combinations
from operator import xor
from functools import reduce

def run(path,solution=None):
 ext=json.loads(Path(path).read_text())
 sol=json.loads((solution or HERE/'prefix5.json').read_text())
 order=sol['order'];plans=sol['plans'];Z=sol['Z']
 tr,orig,w,Y,T,free,init=base.parent()
 rows=orig+[v[-1] for v in tr[:81]]
 initial=rows[:]
 for a,b in ext['pairs']:rows.append(apply(rows,a)&apply(rows,b))
 assert len(rows)==rank(rows)==151
 M=(1<<144)-1
 n=len(order)
 assert n and len(plans)==2*n and len(set(order))==n
 L=sol.get('L') or orth([col(t,0)&M for t in rows[:117]],144)
 assert len(L)==len(Z)==34
 def f(h):
  z=apply(Z,proj(L,h&M))
  return hy(h&((1<<160)-1))^xi(h>>160)^XX(((z>>(16*i))&65535)<<(128*i+80)for i in range(9))
 A=[0,0]+[col(apply(rows,m),0) | (w[i+1][1-j]<<160) for i,(a,b,t) in enumerate(ext["tail"]) for j,m in enumerate((a,b))]
 if 'A' in sol:
  assert len(sol['A'])==190 and all(0<=t<1<<160 for t in sol['A'])
  A=[z|(r>>160<<160)for r,z in zip(A,sol['A'])]
 A=[f(t)for t in A]
 S=[0]+[t for a,b,t in ext['tail']]
 allhead=unique(initial+A[2:]);assert len(allhead)==151
 remain=list(range(29,95))
 q=Emit();W=q.w;O=q.ops
 O.extend(q.tag)
 live=orig[:]
 for pc,u,a,b,z in tr[:81]:
  B=bs(live);q.prod(express(B,a),express(B,b),W[len(live)]);live.append(z)
 assert live==initial
 # 17 fixed affine coordinates consist of the constant, 11 address bits and 5 tags.
 # Keep these coordinates in place when changing the work-wire basis.
 def jump(new):
  nonlocal live
  n=len(live);B=bs(live);basis=unique(new+live)
  assert basis[:17]==orig and len(basis)==n and len(new)<=n
  transform=[express(B,t)for t in basis];cx=[]
  def flip(i,j):
   assert j>=17
   transform[j]^=transform[i]
   cx.append(Op(33,(W[i],W[j]))if i else Op(17,(W[j],)))
  for j in range(17,n):
   if not transform[j]>>j&1:flip(next(h for h in range(j+1,n)if transform[h]>>j&1),j)
   for h in range(17,n):
    if h!=j and transform[h]>>j&1:flip(j,h)
  for j in range(17,n):
   for i in ids(transform[j]^1<<j):flip(i,j)
  assert all(u==1<<j for j,u in enumerate(transform))
  O.extend(reversed(cx))
  pairs=list(combinations(range(1,len(new)),2))
  quad=bs(new+[new[i]&new[j]for i,j in pairs])
  for j in range(len(new),n):
   O.append(Op(80,(W[j],),0))
   for t in ids(express(quad,basis[j])):
    if t==0:O.append(Op(128,(),None,0))
    elif t<len(new):O.append(Op(144,(W[t],),None,0))
    else:
     a,b=pairs[t-len(new)];O.append(Op(160,(W[a],W[b]),None,0))
  live=new
 delta0=delta(5)
 for j in range(1,95):
  for t in ids(S[j]):delta0[t]^=A[2*j]&A[2*j+1]
 # Project out the contribution already known in this prefix.
 suffix=[A[h]for j in remain if j not in order for h in (2*j,2*j+1)]
 stages=initial+[f(a)&f(b)for j,a,b in plans]
 Full=bs(stages+suffix)
 assert len(Full)==151
 affine=[express(Full,x)for x in delta0]
 def addfree(j,pc):
  for t,u in enumerate(affine):
   if u>>j&1:O.append(Op(33,(W[pc],q.D[t]))if pc else Op(17,(q.D[t],)))
 for j in range(len(initial)):addfree(j,j)
 def emit_tail(j):
  z=S[j];a,b=A[2*j:2*j+2];B=bs(live);p=one(z)
  fan=[Op(33,(q.D[p],q.D[h]))for h in ids(z^(1<<p))]
  O.extend(fan)
  q.prod(express(B,a),express(B,b),q.D[p])
  O.extend(reversed(fan))
 for j in range(1,29):emit_tail(j)
 previous=initial[:]
 for u,j in enumerate(order):
  future=orig+[A[h]for t in remain for h in (2*t,2*t+1)]
  required=intersection(live,future)
  assert rank(required)==rank(intersection(previous,future))
  # Input coordinates are placed first even when the intersection returns a different basis.
  keep=unique(orig+required+[xi(sol.get("lo",16))]+live,97)
  assert len(keep)==97
  jump(keep)
  for k in [2*u,2*u+1]:
   tag,x,y=plans[k];a,b=f(x),f(y);B=bs(live)
   assert tag==j
   q.prod(express(B,a),express(B,b),W[len(live)])
   addfree(len(initial)+k,len(live))
   live.append(a&b);previous.append(a&b)
   assert len(live)==rank(live)<=99
  emit_tail(j);remain.remove(j)
  print('added tail',j,'live rank',len(live),'remaining tails',len(remain))
 # Check the actual operations; only the prefix is run. The suffix is evaluated as functions.
 remaining_delta=[apply(suffix,z>>len(stages))for z in affine]
 for j in remain:
  for t in ids(S[j]):remaining_delta[t]^=A[2*j]&A[2*j+1]
 circuit=load(5);circuit.ops=O
 circuit=NativeKMB.parse(circuit.to_bytes())
 for a,b in [(4,5),(5,4)]:
  out,terms,phase,_,_=simulate(5,getwords(a),t=circuit)
  assert not any(phase)and len(phase)==2*n-1 and len(terms)==109+3*n
  assert out[46:]==live[17:]
  for i,v in enumerate(remaining_delta):out[q.D[i]]^=v
  for g in q.tag:
   i,j=g.wires;out[j]^=out[i]
  assert out[:46]==addr+getwords(b)
 missing=rank(live+suffix)-rank(live)
 assert missing==53-2*n and len(remain)==66-n
 print('prefix',circuit.stats())
 print('Forward and reverse checked on 1219 addresses, prefix phase coefficients zero.')
 print('Not a complete circuit. The suffix still needs',missing,'new directions and',len(remain),'tail products.')
 if 'anchors' in sol:
  full=order+[j for j in sol['priority'] if j not in order]
  assert sorted(full)==list(range(29,95))
  def controls(seq):return [A[h] for j in seq for h in (2*j,2*j+1)]
  core=orig+[xi(sol['lo'])]+[f(t) for t in sol['anchors']]
  prev=initial[:];sizes=[]
  for i,j in enumerate(full[:28]):
   req=intersection(prev,core+controls(full[i:]))
   both=unique(req+controls([j]));sizes.append(len(both))
   assert len(both)<=99
   if i==len(order):assert len(bs(req+live))==len(live)
   prev=unique(prev+controls([j]))
  assert len(prev)==151
  W=unique(core+controls(full[26:]))
  assert len(W)<=99
  # Build a triangular sequence of measured functions using the quadratic
  # span of the remaining ones. The first 17 affine coordinates persist.
  B=orig[:];sizes2=[len(B)];plan=[]
  C=bs(B)
  while len(B)<len(W):
   J=list(combinations(range(1,len(B)),2))
   ZS=B+[B[i]&B[j]for i,j in J]
   bp=bs(ZS);pairs=[(i,)for i in range(len(B))]+J
   for t in intersection(W,ZS):
    if add(C,t)[0]:
     plan.append([pairs[j] for j in ids(express(bp,t))])
     B.append(t)
   assert len(B)>sizes2[-1],sizes2
   sizes2.append(len(B))
  assert len(B)==len(W)
  print('linear widths',*sizes)
  print('terminal HMR closure',*sizes2)
  # Suffix circuit has preconditions. The middle is not synthesized here.
  q=Emit();W=q.w;O=q.ops;live=B
  for j in full[28:]:emit_tail(j)
  for i in range(len(B)-1,16,-1):
   O.append(Op(80,(W[i],),0))
   for pair in plan[i-17]:
    if pair==(0,):O.append(Op(128,(),None,0))
    elif len(pair)==1:O.append(Op(144,(W[pair[0]],),None,0))
    else:O.append(Op(160,tuple(W[j]for j in pair),None,0))
  O.extend(q.tag)
  end=load(5);end.ops=O
  end=NativeKMB.parse(end.to_bytes())
  for a,b in [(4,5),(5,4)]:
   out,terms,phase,_,_=simulate(5,getwords(a),t=circuit)
   for i,z in enumerate(affine):out[q.D[i]]^=apply(suffix,z>>len(stages))
   for j in full[len(order):28]:
    for t in ids(S[j]):out[q.D[t]]^=A[2*j]&A[2*j+1]
   seed=out[11:46]+B[17:]
   after,terms,phase,_,_=simulate(5,seed,t=end)
   assert not any(phase)and len(phase)==len(B)-17 and len(terms)==38
   assert after[:46]==addr+getwords(b)and not any(after[46:])
  print('suffix',end.stats())
  print('All 2438 transitions checked with assumed middle values. Middle not synthesized.')

if __name__=='__main__':
 parser=argparse.ArgumentParser()
 parser.add_argument('extension',type=Path)
 parser.add_argument('--solution',type=Path)
 args=parser.parse_args()
 run(args.extension,args.solution)
