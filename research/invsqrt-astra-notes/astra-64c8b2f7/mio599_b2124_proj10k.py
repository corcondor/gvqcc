from pathlib import Path
s=Path('mio599_b2124_triple_affine.py').read_text(encoding='utf-8-sig')
s=s[:s.index('for stop in (16060')].replace('2048,dtype=int','10000,dtype=int')
exec(s)
A={};J=[];done=set();old=[None]*37
target=U[(1,1,1,1)]
def update(f,tag):
 if not f or f in done:return
 done.add(f);z,b=Psolve(f)
 if z:A[z.bit_length()]=(z,b^(1<<len(J)));J.append(tag)
def Psolve(v):
 c=0
 while v:
  d=v.bit_length()
  if d not in A:return v,c
  a,b=A[d];v^=a;c^=b
 return 0,c
for k,q1 in W.items():
 if k>19200:break
 q=q1+[F];changed=[i for i,u in enumerate(q)if u!=old[i]]
 for i in changed:
  x=q[i]
  if not x:continue
  for j,y in enumerate(q):
   if j!=i and y:update(x&y,(k,min(i,j),max(i,j)))
 old=q
 if k in [16060,16371] or k%29==0:
  z,w=Psolve(target)
  if not z:
   got=[tag for i,tag in enumerate(J)if w>>i&1]
   print('CEGAR projection only',n,'cut',k,'rank',len(A),'terms',len(got),flush=True)
   Path('mio599_b2124_proj10k_candidate.json').write_text(json.dumps(got));break
  if k==16060 or k==16371 or k%5==0:print('progress',k,'rank',len(A),'residue support',z.bit_count(),flush=True)
else:print('time window exhausted',flush=True)
print('final',k,'rank',len(A),'row count',n,'found',not Psolve(target)[0],flush=True)

