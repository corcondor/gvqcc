from passive import *
import subprocess
proc=subprocess.Popen(['./supports'],stdin=subprocess.PIPE,stdout=subprocess.PIPE)
st=sym.State()
def obs(a,w):
 try:st.apply(ops[st.clock:a])
 except ValueError as e:
  if str(e)!='unclosed condition':raise
 q=[x.get(frozenset(),0)for x in st.q]
 w=[i for i in w if not any(st.q[i]) and q[i]]
 p=np.zeros(sym.N,dtype=np.uint64)
 for i in w:
  p|=np.unpackbits(np.frombuffer(q[i].to_bytes((sym.N+7)//8,'little'),dtype='u1'),bitorder='little')[:sym.N].astype(np.uint64)<<i
 rng=np.random.default_rng(144)
 p=p[rng.permutation(len(p))]
 proc.stdin.write(f"{a} {len(p)} {sum(1<<i for i in w)}\n".encode()+p.tobytes())
 proc.stdin.flush()
 out=[]
 for j in range(4):
  y=proc.stdout.readline().decode().split();print(y,file=sys.stderr,flush=True)
  candidates=[]
  for z in y[5:]:
   m,v=map(int,z.split(':')); candidates.append(dict(wires=[i for i in w if m>>i&1],words=v))
  out.append(dict(k=int(y[1]),tested=int(y[2]),pass_necessary_condition=int(y[3]),max_rows_needed=int(y[4]),examples=candidates))
 return dict(cut=a,universe=w,subsets=out)
res=[]
for a in [9313,9454,9829,10829,11490,13231,13992,14085,14244,17429,17802]:
 w=range(36) if a<=13231 else dormant(a,dict(cases)[a])[0]
 res.append(obs(a,w))
proc.stdin.close()
assert proc.wait()==0
print(json.dumps(dict(sha256=digest,N=sym.N,rows=res),indent=1))
