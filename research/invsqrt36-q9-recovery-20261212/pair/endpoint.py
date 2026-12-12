"""Two-row exit contract for early36. Original InvSqrt builder Syed Asad Ali."""
from pathlib import Path
import sys,hashlib,json
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'longadder'))
from long import EARLY,SHA,sym,kickmix,segment_cost,NativeKMB
assert hashlib.sha256(EARLY.read_bytes()).hexdigest()==SHA
orig=str(kickmix.Circuit.from_file(str(EARLY))).splitlines()
s=orig[23:]
A=[35,16,34,21,18,1,27]
# Row seeds, target positions and control bits from the actual KMB.
def cases():
 for i in range(11):
  start=9313 if i==0 else 9436+125*(i-1)
  end=9561+125*i
  assert s[start].startswith('CX q16 ') and s[end-1]=='POP_CONDITION'
  cut=9340+125*i
  seq=s[cut:end]
  t=seq.index('CCX q35 '+seq[0].split()[-1]+' q14')
  assert t==4
  assert s[cut+125].startswith('CX ')
  w=[int(s[cut][4:].split()[0]),int(s[cut].split()[-1][1:])]
  for row in s[cut+5:cut+62]:
   if row.startswith(('CCX q16 ','CCX q34 ','CCX q21 ','CCX q18 ','CCX q1 ','CCX q27 ')):
    w.append(int(row.split()[2][1:]))
  w+=list(map(lambda u:int(u[1:]),s[cut+59].split()[2:]))
  assert len(w)==10 and w[1:]==[int(s[cut+125].split()[1][1:])]+w[2:]
  w+=[int(s[cut+184].split()[-1][1:]),int(s[cut+114].split()[1][1:])]
  assert s[cut+114]==f'CX q{w[-1]} q{w[-3]}'
  assert s[cut+105]==f'CX q{w[-2]} q{w[8]}'
  yield i,start,cut,end,w
def bits(q):
 assert not any(any(v) for v in q)
 return [v.get(frozenset(),0) for v in q]
def exit_values(q,w):
 k,*d=w
 a=[q[u]for u in A]+[sym.ALL]
 y=[q[u]for u in d];c=y[9]^y[10]
 seed=sym.ALL^q[k];D=[];p=[];h=seed
 for i in range(8):
  D.append(y[i]^h)
  h^=(a[i]^h)&D[-1]
  p.append(h)
 b=D[0]^a[0]^c
 r=[];E=[];h=b
 for i in range(8):
  # Only the xor of the two entering carries affects each data result.
  E.append((y[i+1]^(a[i+1]^c if i<7 else y[10]))^p[i]^h)
  h^=(a[i]^h)&E[-1]
  r.append(h)
 Y=q.copy()
 Y[A[0]]=a[0]^b;Y[d[0]]=sym.ALL^b;Y[k]^=y[9]
 for j in range(8):Y[d[j+1]]=E[j]
 Y[d[9]]^=r[7]
 return Y,p,r,D,E,seed,b
def contract():
 B=segment_cost(NativeKMB.read(EARLY));rows=[]
 X=sym.State()
 for i,start,t,end,w in cases():
  X.apply(s[X.clock:t])
  V=X.fork();V.apply(s[t:end],True)
  q=bits(X.q);Y,p,r,D,E,k,b=exit_values(q,w)
  m=431-7*i;n=m-7
  phase={}
  for v,u in [(p,m),(r,n)]:
   for j in range(7):phase=sym.add(phase,sym.mul(sym.scalar(v[j]),X.bits[f'b{u+j}']))
  dif=[i for i,(a,z)in enumerate(zip(bits(V.q),Y)) if z!=a]
  dang=sorted(set(V.hmr)&set(' '.join(s[end:]).split()))
  assert not dang and not dif and V.sign==phase and V.stack==[sym.ONE] and not V.rot,(i,dang,dif,list(sym.add(V.sign,phase))[:20])
  assert len(V.hmr)==len(set(V.hmr))==14
  assert all(not Y[v]for v in [9,14,15,30])
  assert B[end]-B[start]==19
  rows.append(dict(span=[start,end],normalized_at=t,indices=w,old_sign_starts=[m,n],
   new_coins=V.hmr,paid=B[end]-B[start],CCZ=[j for j in range(start,end)if s[j].startswith('CCZ')],
   wires_different=dif,phase_difference=len(sym.add(V.sign,phase)),live_new_coins=dang,status='PASS'))
 return dict(parent=SHA,inputs=sym.N,addend=A,clean=[9,14,15,30],cases=rows)
if __name__=='__main__':print(json.dumps(contract(),indent=1))
