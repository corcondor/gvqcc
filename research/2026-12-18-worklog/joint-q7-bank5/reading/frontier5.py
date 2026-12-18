"""Recount active coordinate spaces of the fixed Bank 5 candidate."""
import json,sys,csv
from pathlib import Path
if len(sys.argv)!=2:raise SystemExit("python3 frontier5.py /path/to/bank5_wide.json")
p=json.loads(Path(sys.argv[1]).read_text());H=p['head'];T=p['tail']
def rank(vs):
 basis={}
 for x in vs:
  while x:
   i=x.bit_length()
   if i in basis:x^=basis[i]
   else:basis[i]=x;break
 return len(basis)
def cols(seq,m):return [x&m for u,v,*_ in seq for x in (u,v)]
def run(n):
 m=(1<<(17+n))-1;z=m^((1<<17)-1)
 pending=[p for p in T if (p[0]|p[1])&~m]
 a=cols(H[n:],z);b=cols(pending,z)
 h,t,r=map(rank,[a,b,a+b])
 return n,len(T)-len(pending),h,t,h+t-r,r,r+46+int(n<len(H))
w=csv.writer(sys.stdout)
w.writerow('heads_done tails_done future_head_rank future_tail_rank common_rank joint_rank width_with_target'.split())
for i in range(len(H)+1):w.writerow(run(i))
