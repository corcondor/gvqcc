#!/usr/bin/env python3
"""Two-sided row-local synthesis, including independent quadratic code terms.
Necessary linear relaxation of the physical 4->3 cache replacement.
Explore nonlinear encodings of the four old bits into three new pure-high
functions; exact check uses all output rows, not individual products.
"""
import argparse,random,json,time
from pathlib import Path
from cache_shear import make_data,lin,Span
from row_joint import groups,pack,packout

def probe(node,out,values,leaves,row,ids,extra,seed):
 rng=random.Random(seed);active=[i for i in range(values[0].bit_length()) if i%16==row];n=len(active);one=(1<<n)-1;gm=sum(1<<j for j in ids);vv={j:pack(v,active)for j,v in values.items()};O=Span();dirs=[]
 for j in leaves:
  if O.add(out[j],1<<len(dirs)):dirs.append(out[j])
 labels={j:O.reduce(out[j])[1] for j in list(leaves)+ids};assert all(not O.reduce(out[j])[0]for j in labels);nr=len(dirs)
 goal=0;forms=[]
 for j in leaves:
  a,b=node[j];a0=lin(vv,a&~gm);b0=lin(vv,b&~gm);goal^=packout(vv[j]^(a0&b0),labels[j],n);forms.append((a0,b0,labels[j]))
 for j in ids:goal^=packout(vv[j],labels[j],n)
 oldcodes=[sum(((vv[j]>>i)&1)<<k for k,j in enumerate(ids))for i in range(n)]
 enc=[]
 for h in range(1,16):
  p=(h&-h).bit_length()-1;keep=[i for i in range(4)if i!=p];masks=[(1<<i)^((1<<p)if h>>i&1 else 0)for i in keep];enc.append([sum(((x&m).bit_count()&1)<<j for j,m in enumerate(masks))for x in range(16)])
 for it in range(extra):
  p=list(range(16));rng.shuffle(p);table=[0]*16
  for j,x in enumerate(p):table[x]=j//2
  enc.append(table)
 best=None;solutions=0;rankrange=[]
 for k,table in enumerate(enc):
  zs=[one]+[sum(((table[x]>>b)&1)<<i for i,x in enumerate(oldcodes))for b in range(3)];B=Span();cols=0
  for a,b,l in forms:
   for z in zs:
    for v in (a,b):B.add(packout(v&z,l,n),1<<cols);cols+=1
  q=zs+[zs[i]&zs[j]for i in range(1,4)for j in range(i+1,4)]
  for v in q:
   for i in range(nr):B.add(v<<(n*i),1<<cols);cols+=1
  r,_=B.reduce(goal);rankrange.append(len(B.b));w=r.bit_count()
  if not r:solutions+=1
  if best is None or w<best:best=w
 return dict(row=row,ids=ids,addresses=n,output_rank=nr,tests=len(enc),linear_encodings=15,nonlinear_encodings=extra,relaxed_feasible=solutions,best_residual_weight=best,min_rank=min(rankrange),max_rank=max(rankrange))

def main():
 p=argparse.ArgumentParser();p.add_argument('parent',type=Path);p.add_argument('receipt',type=Path);p.add_argument('--banks',nargs='+',type=int,default=[2,4,6,8,12]);p.add_argument('--extra',type=int,default=16);a=p.parse_args();rows=[]
 for k in a.banks:
  _,node,out,values,cache,leaves=make_data(a.parent,k)
  for row,ids in groups(node,values,cache).items():
   t=time.monotonic();r=probe(node,out,values,leaves,row,ids,a.extra,61201+16*k+row);r.update(bank=k,seconds=round(time.monotonic()-t,3));rows.append(r);print(json.dumps(r),flush=True)
  a.receipt.write_text(json.dumps(rows,indent=2)+'\n')
if __name__=='__main__':main()
