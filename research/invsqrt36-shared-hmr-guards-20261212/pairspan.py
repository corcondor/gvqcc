from screen import *
ops=parsed('small.ops')
cc=[i for i,(o,*_) in enumerate(ops) if o=='CCZ']
depth=0
free=set()
for i,(o,*_) in enumerate(ops):
 if not depth:free.add(i)
 depth+=(o=='PUSH_CONDITION')-(o=='POP_CONDITION')
nm=set()
times={}
for i in cc:
 # Quadratic forms are invariant under unconditional affine gates, so
 # only add cutpoints following the next non-affine operations.
 later=[j for j in sorted(free) if i<j<i+275 and ops[j-1][0] in ('CCX','CSWAP','HMR') and (ops[j-1][0]!='HMR' or j-i<22)]
 times[i]=[i]+later[:10]
 nm.update(times[i]); nm.update(cc)
rng=random.Random(419)
xs=list(range(1,19001))+[rng.randint(1,N) for _ in range(5000)]
h=replay(ops,xs,419,nm)
ret={}
for i in cc:
 w,g,*_=h[i];v=prod(w,ops[i][1])&g
 base={};cols=[];seen=set();sol=None
 for j in times[i]:
  q=h[j][0]
  values=[q[x]&g for x in range(36)]+[g]
  for a,b in combinations_with_replacement(range(37),2):
   u=values[a]&values[b]
   if not u or u in seen:continue
   seen.add(u)
   cid=len(cols);cols.append((j,a,b))
   m=1<<cid
   while u:
    k=(u&-u).bit_length()-1
    if k not in base:
     base[k]=(u,m);break
    u0,m0=base[k];u^=u0;m^=m0
  d=v;m=0
  while d:
   k=(d&-d).bit_length()-1
   if k not in base:break
   u0,m0=base[k];d^=u0;m^=m0
  if d==0:
   sol=[c for k,c in enumerate(cols) if m>>k&1];break
 matches=[]
 for j in cc:
  if not i<j<=i+512:continue
  q,gj,*_=h[j]
  d=v^(prod(q,ops[j][1])&g)
  m=0
  while d:
   k=(d&-d).bit_length()-1
   if k not in base:break
   u0,m0=base[k];d^=u0;m^=m0
  if not d:
   matches.append({'j':j,'overlap':(g&gj).bit_count(),'corrections':[c for a,c in enumerate(cols) if m>>a&1]})
 ret[i]={"rank":len(base),"cuts":times[i],"matches":matches}
 print(i,len(base),[(m['j'],m['overlap'],len(m['corrections'])) for m in matches],flush=True)
Path('pairspan.json').write_text(json.dumps(ret,indent=2))
