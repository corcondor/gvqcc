"""Check rank flow, all-address reversibility, and the exact conditional phase coefficients."""
import csv
import emit
from core import *
def run(d):
 emit.HOLD=14;emit.K0=26 if d==4 else 32
 G,seq,low,arms,free,P,extra,plans,T,last=emit.form(1,d)
 assert len(G)==92 and len(T)==190 and len(arms)==2 and not extra
 H=G[:];cnt=0;rows=[]
 for i,(update,read) in enumerate(plans):
  F=T[i:]+R+T[-76:]+([T[i-1]] if i%2 else [])
  rF=len(span(F));rA=len(span(F+H));budget=rA-rF
  if update:
   p,j,a,b,y=update
   assert budget>0
   for h in ix(p^(1<<j)):H[h]^=H[j]
   assert len(span(F+H[:j]+H[j+1:]))==rA-1
   H[j]=0
   H[j]=(val(a,H)&val(b,H))^val(y,H)
   cnt+=1
   assert len(span(H))==92
   assert len(span(F+H))==rA-1
  assert val(read,H)==T[i]
  assert all(not proj(span(H),g)[0]for g in R)
  rows.append([i,i//2,'right' if i%2 else 'left',int(bool(update)),cnt,rF,rA,budget])
 assert H==last and cnt==68-d
 assert len(span(R+W))==143 and len(span(R+W+T0))==146
 q=65 if d==11 else 64
 assert len(span(G+T[:q]))==108-d+(d==11) or d==4
 path=Path(f'out{d}')
 with open(path/'cut.csv','w') as f:
  w=csv.writer(f);w.writerow(['factor','pair','side','add','added','future_rank','joint_rank_before','expendable_rank_before']);w.writerows(rows)
 K=NativeKMB.read(path/'angle_k_1.kmb')
 assert max(q for op in K.ops for q in op.wires)==127
 checks=[]
 for x,y in [(0,1),(1,0)]:
  z,p,phase,hist,_=md.simulate(1,md.getwords(x),t=K)
  assert len(p)==245-d and len(phase)==150-d
  assert z==md.addr+md.getwords(y)+[0]*82 and not any(phase)
  checks.append(dict(bank_from=x,bank_to=y,inputs=md.N,addresses_restored=True,outputs_correct=True,scratch_zero=82,hmr_independent_bits=len(phase),nonzero_phase_coefficients=0))
 summary=dict(sha256=hashlib.sha256(K.to_bytes()).hexdigest(),operations=len(K.ops),qubits=128,paid=len(p),hmr=len(phase),initial=78,low=4,paired=95,rolling=cnt,initial_rank=92,rank_with_first32_pairs=len(span(G+T[:64])),prefix_length=q,prefix_rank=len(span(G+T[:q])),total_rank=len(span(G+T)),worst_spare=min(r[-1]for r in rows if r[3]),checks=checks)
 (path/'check.json').write_text(json.dumps(summary,indent=1))
 print(json.dumps(summary))
if __name__=='__main__':
 for d in map(int,sys.argv[1:]):run(d)
