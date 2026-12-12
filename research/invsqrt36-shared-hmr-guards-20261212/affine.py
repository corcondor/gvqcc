from screen import *
op=parsed('small.ops')
cc=[i for i,(o,*_) in enumerate(op) if o in ('CCX','CSWAP')]
def want(i,w):
 o,q,_,_=op[i]
 return (w[q[0]]&w[q[1]],q[-1:]) if o=='CCX' else (w[q[0]]&(w[q[1]]^w[q[2]]),q[1:])
def fit(w,g,need,exclude, active=True):
 base={}
 for j in [36]+[k for k in range(36) if k not in exclude]:
  b=(g if j==36 else w[j]&g)
  u=1<<j
  while b:
   p=b.bit_length()-1
   if p not in base:
    base[p]=(b,u);break
   v,a=base[p];b^=v;u^=a
 b=need&g; m=0
 while b:
  p=b.bit_length()-1
  if p not in base:return None
  v,a=base[p];b^=v;m^=a
 return m
def terms(m):
 return [j for j in range(37) if m>>j&1]
def term_eval(p,w,g):
 r=0
 for j in p:r^=g if j==36 else w[j]
 return r&g
rng=random.Random(701)
xs=list(range(1,2049))+[rng.randint(1,N) for _ in range(8192)]
h=replay(op,xs,701,set(cc))
out={}
for i in cc:
 w,g,*_=h[i]
 n,e=want(i,w)
 p=fit(w,g,n,e)
 if p is not None:out[i]=terms(p)
print('first',len(out),flush=True)
for xs,seed in [(list(range(1,65537))+[rng.randint(1,N) for _ in range(32768)],703),(range(1,300001),704)]:
 h=replay(op,xs,seed,set(out))
 for i,p in list(out.items()):
  w,g,*_=h[i]
  n,e=want(i,w)
  if (n&g)!=term_eval(p,w,g):del out[i]
 print('panel',len(xs),len(out),out,flush=True)
Path('affine_candidates.json').write_text(json.dumps(out))
