from faster import *
import random
def score(G):
 B=bs([tensor(v,t)for a,b,t in G for v in(a,b)])
 assert len(B)==188
 sol=[red(B,x)for x in diffs]
 assert all(not z for z,l in sol)
 init=[v[0] for v in rows]
 spec=[XX(g[2] for j,g in enumerate(G)if (m>>(2*j))&3==3) for _,m in sol]
 loss=XX(init[i]^spec[i]for i in ids(d))
 return loss
def run(line):
 s,P,pt,G=pools(line)
 rng=random.Random(s)
 X,Y=lift(G)
 sel=intersection(X,Y)
 if len(sel)<90:return
 for _ in range(6):
  p=sorted([G[i] for i in sel])
  opts=extend(p,pt)
  keys=list(opts)
  if rank([z for x in keys for z in x])==8:
   best=31
   for j in range(80):
    B={};trail=[]
    seq=keys[:];rng.shuffle(seq)
    for u,v in seq:
     if all(red(B,z)[0] for z in (u,v,u^v)):
      add(B,u);add(B,v);trail.append(rng.choice(opts[(u,v)]))
     if len(B)==8:break
    if len(B)<8:continue
    g=p+trail
    r=score(g)
    if r.bit_count()<best:
     best=r.bit_count()
     info=dict(bank=k,dual_line=line.strip(),gates=g,residual=hex(r),residual_weight=best)
     print(k,best,hex(r),flush=True)
    if best<=9:break
   if best<31:
    (S/f'{k}.json').write_text(json.dumps(info,indent=2))
    return True
  rng.shuffle(G)
  sel=intersection(*lift(G))
if __name__=='__main__':
 for i,line in enumerate(open(S/f'{k}.out')):
  if i>=int(sys.argv[2] if len(sys.argv)>2 else 0) and run(line):break
