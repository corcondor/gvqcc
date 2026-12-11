# SPDX-License-Identifier: Apache-2.0
# CRT head-chain adjacent-row adapter. Reference model, not a KMB emitter.
import sys, random, json, hashlib
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parent/'rebuild-parent61/d34guard/word_model'))
from field_setup import M,v
from triangular_lift import endpoint
def trim(x):return M.trim(list(x))
def add(a,b):return trim(M.padd(a,b))
def mul(a,b):return trim(M.pmul(a,b))
def exact(a,b):
 q,r=M.pdivmod(a,b);assert not trim(r);return trim(q)
def gcdext(a,b):
 a,b=trim(a),trim(b)
 s0,s1=[1],[];t0,t1=[],[1]
 while b:
  q,r=M.pdivmod(a,b);a,b=b,trim(r)
  s0,s1=s1,add(s0,mul(q,s1));t0,t1=t1,add(t0,mul(q,t1))
 if not a:return [],[],[]
 f=M.inv(a[-1]);return trim(M.pscale(a,f)),trim(M.pscale(s0,f)),trim(M.pscale(t0,f))
def derivative(p):return trim([p[j] if j&1 else 0 for j in range(1,len(p))])
def sqrtpoly(p):
 assert all(not p[j] for j in range(1,len(p),2))
 return trim([M.sqrt(p[j]) for j in range(0,len(p),2)])
def bottom_row(heads):
 R,S=[],[1]
 for j,head in enumerate(heads):
  R,S=mul(v.C.q(v.SLOT_NODE[j]),S),add(R,mul(head,S))
 return R,S
def pair(heads,N0,D0):
 N0,D0=trim(N0),trim(D0)
 g,u,w=gcdext(D0,N0)
 assert g
 R,S=bottom_row(heads)
 D=add(mul(R,N0),mul(S,D0))
 assert D==trim(v.synth(heads,N0,D0)[1])
 A=add(mul(R,u),mul(S,w))
 # complementary endpoint vector (u,w) has determinant g
 C=sqrtpoly(derivative(mul(A,D)))
 return D,A,C,g
def main():
 rng=random.Random(202612110925)
 result={'attempts':0,'model_extractor_failures':0,'reference_failures':0,'adapter_failures':0,'checked':0,'checked_roots':0,'by_weight':{}}
 for wt in range(36):
  row={'attempts':0,'model_extractor_failures':0,'reference_failures':0,'adapter_failures':0,'checked':0,'checked_roots':0}
  for rep in range(8):
   result['attempts']+=1;row['attempts']+=1
   truth,_,_=v.make(rng,wt)
   try:
    S=M.syndromes(truth);_,yd,g,f=v.data8(S);heads,flags,c=v.extractor_old(yd)
    lo,hi,_=v.gauge_or(c)
    a=v.pass_e(heads,M.mul(lo,g[0]),lo,v.e_init(lo,*g,True),True)
    b=v.pass_e(heads,M.mul(hi,f[0]),hi,v.e_init(hi,*f,False),False)
    n,d,_=endpoint(a,b)
    N,D=v.synth(heads,n,d)
   except Exception as e:
    result['model_extractor_failures']+=1;row['model_extractor_failures']+=1;continue
   # reference D,N must already encode true support/residue, else do not credit adapter.
   dd=derivative(D);bad=False
   for x,e in truth.items():
    den=M.mul(M.mul(x,M.peval(v.U,x)),M.peval(dd,x))
    if M.peval(D,x) or not den or M.peval(N,x)!=M.mul(e,den):bad=True;break
   if bad:
    result['reference_failures']+=1;row['reference_failures']+=1;continue
   try:
    D2,A,C,gcd=pair(heads,n,d)
    assert trim(D)==D2
    for x,e in truth.items():
     # sqrt(weighted amplitude)=sqrt(g)/(x*C), as U=x^2 product(q).
     ca=M.peval(C,x);ga=M.peval(gcd,x)
     assert ca and ga
     V=M.mul(M.sqrt(ga),M.inv(M.mul(x,ca)))
     assert M.mul(V,V)==M.mul(e,x)
    result['checked']+=1;row['checked']+=1
    result['checked_roots']+=wt;row['checked_roots']+=wt
   except Exception as e:
    result['adapter_failures']+=1;row['adapter_failures']+=1
  result['by_weight'][str(wt)]=row
 print(json.dumps(result,indent=2));Path('crt-wronskian-receipt.json').write_text(json.dumps(result,indent=2))
if __name__=='__main__':main()
